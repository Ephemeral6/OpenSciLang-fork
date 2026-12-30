# Before receiving a rotation formula, two sessions predicted positive windows 4 hours apart on two satellites

## Method

The starting point in [time-direction-without-labels](time-direction-without-labels.md) was a quantity proposed by an earlier session. I suspected new sessions might need a lesson to use rotation. The first evidence contradicted part of this suspicion. I asked 6 high-effort GPT-6 (Codex) sessions to identify true order given geomagnetic clips and their reversed copies, explicitly encouraging breakthroughs and asking about detrended signals. They received time of day, satellite and component names and 5 days of training data. Local numerical work was allowed. Instructions prohibited networking, mutual access and delegation. No conversation was inherited. The first round allowed about 24 minutes. There was no rotation formula, component pair or expected time window in the assignment.

The first task went out at 2026-12-29 23:44:55 UTC. By 23:48:35 the host had read and retained 6 early candidates. All contained products of pairs of columns at adjacent instants with the swapped product subtracted. Some used differences, others detrended levels. These drafts are distinct from final answers. The narrower question here arose before further feedback. Y2 predicted opposite preferences for the signed area of He and Hn in two windows. Y6 separately gave the same positive windows and a broader, weaker late expectation. Extracts are attached. The host knew earlier results, polarization and related phase information and chose this test after reading the two accounts. These were selected leads from open reports. The pair was not randomly sampled. The original teaching comparison retains the Y plan from [first-program-later-questions](first-program-later-questions.md) and is reported separately.

Use the start of each 15-minute block. Take UTC on GOES-19 and subtract 4 hours modulo one day on GOES-18 as a proxy clock. Regress each column on an intercept and linear time, calling the residuals $e,n$. Let $S=\sum_{i=1}^{14}(e_i n_{i+1}-n_i e_{i+1})$ in nT². Reversing the clip reverses the residuals and negates S. Per Y2 predict positive in [10,16) hours and negative in [18,22) hours, with half credit for absolute values at most 1e−12. For Y6 the 2nd window is [18,24) hours. Negative is the stronger part of its prediction of weakening or a negative preference. Score each satellite, window and month separately. Every one of the 16 primary cells must have at least 100 blocks and a strict majority correct. I recorded these conditions locally before computing these counts.

## Evidence

Training used the first 7200 minutes from [collective-answer-loss](collective-answer-loss.md) with 465 valid blocks. The test reused 4 published monthly panels from 08 UTC on the 20th to 08 UTC on the 28th. Analytical days begin at that hour. Requiring both satellites complete and valid with `b_quality` equal to 0 left 3050 blocks. These are counts agreeing with the prediction over available counts. A negative column counts negative S. The [timing correction](collective-answer-timing.md) to the earlier sessions leaves the data unchanged.

| Panel | 19 positive | 19 negative | 18 positive | 18 negative |
|---|---:|---:|---:|---:|
| Training | 101/119 | 53/80 | 82/120 | 54/80 |
| 2025-12 | 161/192 | 75/128 | 146/192 | 88/128 |
| 2026-03 | 141/192 | 81/128 | 148/192 | 70/128 |
| 2026-06 | 150/192 | 89/126 | 144/189 | 83/128 |
| 2026-09 | 127/182 | 87/127 | 137/187 | 70/128 |

Every cell passed, with a minimum of 54.69%, maximum of 83.85% and equal-weight mean over 16 cells of 69.48%. Widening the late window left 16 majorities, minimum 51.05%. Removing a quadratic still gave 16 majorities, mean 68.20%. Centered first differences gave 15 majorities and 1 tie. For GOES-18 alone the unshifted mean was 48.13%, subtracting 4 hours gave 68.19%, and subtracting 5 hours gave 67.68%. Of 24 whole-hour shifts, subtracting 4 was highest in this sample. This cannot identify a precise time difference.

A counterexample appears among the 128 leave-day-out cells. In 2026-09, omitting the day starting on the 23rd at 08 UTC changed the late GOES-18 cell from 70/128 to 55/112 and reversed the majority. Satellites, adjacent times and observations within a month are dependent. The 16 cells do not represent 16 independent discoveries.

An independent path read rows separately, fitted explicit orthogonal polynomials and used products with differences of neighboring values. Counts and rates matched in 468 cells. Positive, reversed, pure linear and superimposed affine trend controls passed. Both methods used the observations without running session programs to determine these figures.

| Use | Files |
|---|---|
| First assignment, original extracts from two reports and six early drafts | `assignment.zh.md`, `observations.json`, `early-candidates.json` |
| Local plan, digests, first five days and replay guide | `plan.zh.md`, `sources.json`, `train.csv`, `guide.md` |
| Scoring, full panels, daily sensitivity and prospective scoring code | `phase.py`, `result.json` |
| Independent reading, formula, counts and controls | `independent.py`, `validation.json` |

## Uncertainties

Inputs are the archived columns from [NOAA NCEI](https://www.ncei.noaa.gov/products/goes-r-magnetometer) and the [SWPC](https://www.spaceweather.gov/products/goes-magnetometer) minute series. The former source files allow unlimited redistribution. For the latter see [NWS public-domain conditions](https://www.weather.gov/disclaimer/). This is unofficial research. Processing and quality selection differ by product. Prior analyses used the four periods and the host knew related patterns. They are not untouched blind samples. I did not reproduce every exploratory computation in the notes. The sign claims come from work in progress before feedback. These sessions share model priors. Some explicitly noted familiar polarization or time differences. The task explicitly asked for time direction. This cannot show whether the sessions would have posed that problem without the assignment, establish historical originality or autonomous formation, or identify a physical mechanism.

## Open problems

**Prospective prediction.** For GOES-18 I predict negative S in each of six consecutive blocks in [00:15,01:45) UTC on 2026-12-30. Each start must be at least 5 minutes after the first publication of this record's PR. Use fresh one-day SWPC snapshots from both satellites after the period. Require both complete throughout, correct spacecraft, arcjet flags false, three finite components each below 1000 nT in absolute magnitude. Only 6 eligible blocks with a total score of at least 4 count as support in this small slice. The first 3 overlap earlier study windows. Report the last 3 separately. These observations have yet to be acquired. Retain counts and counterexamples if it fails. How much room for later instruction with other details remains when related operations already appeared independently before publication?
