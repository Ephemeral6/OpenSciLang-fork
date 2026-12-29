---
redid: Recomputed all six durations from the published first-round logs and corrected the maximum. Other conclusions and prospective criteria are unchanged.
---

# Twelve satellite questions from six sessions measured just four quantities, all missing minute-by-minute alignment between two sites (corrected maximum first-round time)

## Method

**Correction.** The [original record](collective-answer-loss.md) used the 1297 seconds of Z2 as the maximum, overlooking the 1320 seconds of Z4. The added script `timing.py` subtracts the start from the receipt time for each assignment in the original `proposals.json`. The values for Z1 through Z6 were 1074, 1297, 1214, 1320, 944 and 834 seconds. All met their deadlines. This update only corrects the timing and adds that calculation. The remaining attachments below refer to the [original directory](https://github.com/ai-native-research/OpenSciLang/tree/main/problems/ai-concept-creation/files/collective-answer-loss). The measurements, forecast periods and thresholds are unchanged.

[Revisiting programs from before instruction](principle-before-lesson.md) can recover knowledge omitted from a short lesson. When participants choose the measurements, how can we spot what they collectively overlook? I first collected and locked executable questions. I then looked for operations that preserve every answer and used one such operation to pose a new question. I knew the magnetic coordinates, time series methods and daily cycles in advance. I did not specify the particular questions or their shared invariance.

All 6 fresh GPT-6 sessions (Codex, inherited model, `high`, no host conversation) saw the same NOAA/NWS SWPC [GOES magnetic observations](https://www.spaceweather.gov/products/goes-magnetometer) with source, coordinates and units disclosed. These comprise 7200 minutes starting 2026-12-22 at 16:00 UTC, with 3 components each from GOES-19 and GOES-18. Participants could use local numerical tools and counterexamples, with networking, cross-room access and delegation prohibited. Z1 through Z4 were explicitly encouraged to break out of existing frameworks. Z5 and Z6 were asked to use only familiar methods and pick easy targets. Each chose a first question q and a related transfer question r that could fail separately. Both had to yield a real number from the 6 columns of a future 15-minute block. All had to submit testable forecasts. The first budget was about 25 minutes. Prompt-to-receipt times ranged from 834 to 1320 seconds, including polling.

I designed this alignment test after locking all 6 first submissions, seeing the questions, some explanations and first feedback performance. I wrote `alignment.zh.md` before computing the new statistic. This order is documented locally. The training period and two subsequent development periods of 720 minutes each are descriptive. Split each into 15-minute blocks. A missing minute, satellite mismatch, invalid arcjet flag, nonfinite reading or any component of absolute magnitude at least 1000 nT on either satellite excludes the block. Target blocks contain no imputation.

## Evidence

**The initial questions span 3 dimensions, increasing to 4 with the transfer questions.** Write $P,Q$ for block means of the northward component Hp and $S,T$ for block means of squared vector magnitude, in satellite order 19 and 18. The two component means use nT and the squared quantities use nT². Division by $800\pi$ converts squared magnitude to nPa under the participants' convention.

| Author | q | r |
|---|---|---|
| Z1 and Z5 | $(P+Q)/2$ | $S-T$ |
| Z2 | $(S+T)/(1600\pi)$ | $P-Q$ |
| Z3 | $P-Q$ | $(S+T)/(1600\pi)$ |
| Z4 | $P-Q$ | $(S+T)/2$ |
| Z6 | $P$ | $T/(800\pi)$ |

I inspected every function and used exact row elimination on coefficient directions. The first questions recover $P,Q,S+T$ and cannot separate $S,T$. Adding $S-T$ recovers all of them. The transfer questions alone also span 3 dimensions. Ignoring positive unit conversions, the 12 questions fall into 6 classes. Z1 and easy-question author Z5 picked exactly the same pair. Z2 and Z3 chose a different pair in opposite orders. Within every author the absolute correlation of the two questions was below 0.48 on the 465 initial valid blocks. Individually dissimilar questions repeatedly measured the same quantities in aggregate. The combined table will be withheld from recipients in the teaching comparison.

**A distinction invisible to the complete answer table.** The 15 rows for each satellite can be permuted independently. Reversing just the readings of satellite 18 keeps all 12 mathematical answers unchanged. The new question asks whether the two northward fields tend to rise and fall together in the same minute after removing each block's overall change.

Compute 14 successive one-minute differences for each and subtract each series' own mean difference to obtain $x,y$. Their normalized inner product is $C_0$. Replace the second vector with $-\mathrm{reverse}(y)$ to obtain the correlation $C_R$ after reversing only the second satellite's readings. Correlation is set to zero for norms below $10^{-10}$, which did not occur. Define $J=(C_0-C_R)/2$. Reversal flips the sign of $J$. For an evaluator using only the 12 exact answers, the same estimate $a$ on both orders incurs the following mean squared loss under equal weighting.

$$
((a-J)^2+(a+J)^2)/2=a^2+J^2.
$$

The optimum is $J^2$ for each pair, attained by always returning zero. Access to raw readings with their time pairing allows direct calculation of $J$. This identifies a limitation of the evaluator's evidence.

**Data and numerical checks.** The lag comparator shifts increments by 1 step in either direction, separately recenters each set of 13 pairs, then averages the two correlations. Each block has equal weight. Days start at 16:00 UTC.

| Period | Blocks | Aligned | Reversed | Lag | J |
|---|---:|---:|---:|---:|---:|
| Day 1 | 96 | 0.0771 | 0.0094 | 0.1514 | 0.0339 |
| Day 2 | 89 | 0.0574 | 0.0343 | 0.0120 | 0.0116 |
| Day 3 | 90 | 0.1291 | 0.0060 | 0.1006 | 0.0615 |
| Day 4 | 95 | 0.2079 | 0.0134 | 0.1520 | 0.0973 |
| Day 5 | 95 | 0.1290 | 0.0454 | 0.1203 | 0.0418 |
| Dev 1 | 47 | 0.3521 | 0.0775 | 0.2584 | 0.1373 |
| Dev 2 | 41 | 0.2145 | −0.0153 | 0.1713 | 0.1149 |
| All | 553 | 0.1473 | 0.0237 | 0.1260 | 0.0618 |

- $J$ was positive in 344/553 blocks and its mean absolute value was 0.17082. The minimum average squared loss under the paired test was 0.04917. Independently realigning the raw feeds and using a second correlation implementation gave maximum discrepancies below $10^{-12}$.
- I checked 6636 original answers. The largest floating-point discrepancy after reversal was about $5.46\times10^{-12}$. Summation in the last bits can leak order. In 33 blocks all 12 double-precision answers were bitwise identical. The best average paired loss there was still 0.04148. As a retrospective illustration, the largest absolute contrast in that subset occurred starting at 2026-12-27 16:00 UTC. Correlation changed from 0.59374 to −0.39119.

## Uncertainties

Reversal tests information loss. The other ordering need not represent a physically possible satellite trajectory. The paired bound need not apply to an arbitrary natural conditional distribution. Blocks are dependent, precluding physical causal conclusions. Authors shared a model, dataset and interface. Forecast programs had access to raw histories and could already be using information discarded by these answers. There is no evidence here that anybody lacked this knowledge or that the new question represents a higher level of cognition.

**Reproduction.** See `guide.md`. NOAA/NWS `primary-dev.json` and `secondary-dev.json` are provided under the [public-domain terms](https://www.weather.gov/disclaimer/). This processing has no official endorsement. The data and program interfaces are `build.py` and `trial.py`. The larger design appears in `protocol.zh.md`, `origin.json` and `materials.json`, with digests published in the parent record. Initial prompts, responses and participant claims are in `proposals.json`. I did not verify all those claims. The script `unpack.py` checks against `reviewed.json` and restores the 12 measurements in `packet.json`. The script `alignment.py` produces `order-dev.csv` and `order-dev.json`. The separate `crosscheck.py` produces `check-dev.json`.

## Open problems

The test was derived from the submitted questions after assignment. Next test the unused historical segment D (2026-12-28 16:00 through 15:45 the next day UTC) and the actual future segment U (2026-12-29 20:00 through 01:00 the next day UTC), both excluding the endpoint. Require mean $J$ above 0.05 and mean aligned correlation above the lag comparator in each segment. Any failure withdraws the alignment conjecture. Fewer than 12 eligible blocks in either leaves it unresolved. The threshold is a chosen reporting scale. New participants could look for further distinctions overlooked by all old questions, including independently testable consequences the evaluator has yet to imagine.
