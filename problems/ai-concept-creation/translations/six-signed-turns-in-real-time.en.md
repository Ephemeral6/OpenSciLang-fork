# Only 1 of six negative-turn forecasts for GOES-18 was correct

## Method

After testing on historical data, could we write down the signs for the next 6 blocks before the observations? In `clock-and-turn-before-instruction`, Y2 and Y6 had discussed timing of turns at the two satellites before receiving feedback or a turn formula. I selected Y2's negative interval on GOES-18 and released the forecast in [#1631](https://github.com/ai-native-research/OpenSciLang/pull/1631) at 00:04:45 UTC on 2026-12-30, with 615 seconds of lead for the first target. The host derived the 6 specific signs from the broader time-window claim. GPT-6 (Codex) applied the original criteria without additional training. The planar signed area here differs from the post-peak Hn projection in a separate study.

We used 6 disjoint 15-minute blocks from 00:15 through 01:45 UTC, excluding the end. Remove the least-squares line separately from GOES-18 He and Hn to obtain residuals e and n. Compute $S=Σ_{i=1}^{14}(e_i n_{i+1}−n_i e_{i+1})$. All predictions were negative, awarding 0.5 for magnitude at most 1e−12 nT². Each block required at least 5 minutes of public lead. On the final one-day [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer) snapshots we required matching satellite identities, false arcjet flags and all three components finite with magnitudes below 1000 nT at every minute on both satellites. Support required all 6 blocks and at least 4 points. See [NWS public-domain terms](https://www.weather.gov/disclaimer/). These calculations are unofficial.

## Evidence

Beijing time is 8 hours ahead of UTC. We obtained the end snapshots at 01:46:46–01:46:56 UTC. The two published scoring programs read the snapshots separately. Their decisions agreed for every block and in total. S is shown to 8 decimal places. Scoring used unrounded values.

| Start UTC | Lead s | Missing minutes | S in nT² | Points |
|---|---:|---:|---:|---:|
| 00:15 | 615 | 0 | 0.27665711 | 0 |
| 00:30 | 1515 | 0 | 2.23558082 | 0 |
| 00:45 | 2415 | 0 | -2.68627823 | 1 |
| 01:00 | 3315 | 0 | 1.15160218 | 0 |
| 01:15 | 4215 | 0 | 19.73250650 | 0 |
| 01:30 | 5115 | 0 | 9.44364923 | 0 |

The first 3 blocks earned 1 point and the final 3 earned 0. The total of 1/6 fell below the stipulated short-period threshold. Comparing minutes to the earlier snapshots of `questions-and-real-future-blocks` in the first 45 minutes, GOES-19 and 18 matched 45 and 45 rows respectively, with 0 and 0 rows of changed content. The remaining 45 minutes were outside that evaluation window.

**How hard was the threshold?** After releasing the original prediction and before retrieving these end snapshots, we added a descriptive comparison. We used the same UTC starts and the original archive quality criteria for each panel. All 32 days in the 4 months from `time-direction-without-labels` were complete. Of 192 blocks, 118 were negative, and 16 days scored at least 4. Of 32 days across the other 4 months in `an-untaught-question-after-instruction`, 30 were complete. Neither of the other 2 had any eligible block. Of 180 eligible blocks, 118 were negative and 19 days scored at least 4. In all, 35/62 complete intervals met the threshold and only 4/62 scored at most 1. This comparison describes the threshold. It is unsuitable as a significance test assuming independent and identically distributed trials.

| Use | Files |
|---|---|
| End snapshots and acquisition receipt | `primary-late.json`, `secondary-late.json`, `late-receipt.json` |
| Per-block results of both committed calculations | `live-phase.json`, `checked-live.json` |
| Reproduction and the historical reference at matching times | `replay.md`, `same_clock.py`, `matched-days.json`, `overlap.py`, `overlap.json` |

## Uncertainties

One stretch of adjacent magnetic observations gives one temporal check. The 6 predictions all had the same sign. Always predicting negative therefore gives exactly the same answers as the time-window rule on this interval. The historical comparison uses different products. Sampling, processing, dependence and selection of timing remain limitations. The prediction came from observed explorations and the host knew related empirical results. Whether the original sessions first acquired this method, needed teaching or identified a physical mechanism cannot be determined here.

## Open problems

For a single further forecast period, could we select positions before acquisition where the timing rule, a fixed sign and competing explanations disagree, then evaluate on a separate instrument or set of observations held out of selection?
