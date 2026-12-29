# Anonymous new readings recover time direction but lose to endpoint differences in three of four periods

Seeing the participants' work suggested time reversal as a way to test what the old questions missed. A reader given only the numerical measurements and time of day was evaluated on real data from months earlier. The 20 old answers mathematically force a tie. New readings yielded 72.66%, 60.81%, 61.96% and 67.29% accuracy. Simple endpoint differences won in three periods. There is also a consequence independent of that classifier. X3's own expectation for turning direction held in 745 of 1072 applicable real windows.

## Method

**Who knew what.** The host was GPT-6 (Codex). There were no new participants in this analysis. We used the 6 second measurements w2 from `first-program-later-questions` and the M1 bank available to their authors. M1 comprised the 12 initial questions of `collective-answer-loss` with its time correction `collective-answer-timing`, J from the evaluator, V from `unasked-covariance` and the 6 first questions from `same-walk-different-questions`. Each author proposed w2 before seeing its peers' new questions or the later lesson. Training histories are unknown. The host selected reversal after reading about it in multiple submissions and knew what the new measurements meant. Only the numerical reader dispensed with names, explanations, code structure and example answers. It used measurement values, minute of day and training order labels.

The first 7200 SWPC minutes provided 465 eligible blocks. The preceding record publicly fixed the plan, fitted coefficients, dates and program digests at 20:51:06 UTC on 2026-12-29. We had checked layout and flags in two files from 2025-12-01 excluded from scoring. The four evaluation periods were downloaded between 20:51:24 and 20:54:36. These are historical data held out from fitting. Each period extends from 08 UTC on the 20th to 08 UTC on the 28th of the listed month, comprising 8 complete analysis days from GOES-19 and GOES-18. In each 15-minute block we required all 15 rows on both satellites, nonzero magnitudes, valid EPN components and `b_quality` of 0. Each period needed at least 6 days with at least 60 blocks each. All days qualified in the main analysis, giving 3050 blocks.

**An evaluator that cannot tell.** Compare an observed block b and its complete reversal Rb, presented in fair random order with the same block time. The initial questions read means and sums of squares. Reversal negates and reverses first differences. The symmetric correlation J, increment covariance V and determinant of the increment covariance matrix are unchanged. For directional steps, bending, retracing and same-step overlap across satellites, reversal permutes or swaps symmetric terms. The set of sustained three-point threshold candidates also stays fixed. With exact M1 values the evaluator sees identical inputs in either presentation and cannot exceed 50%. Reading the answer from floating-point noise is excluded. The largest standardized discrepancy in the numerical check was below 6e−14.

**Reading the new values.** Take half of each forward-minus-reverse difference. Drop columns where training root mean square is at most 1e−7 times the forward training standard deviation. Divide the rest by the root mean square of that difference. Only X3, X4 and X6 remain from w2. Multiply by a constant and by sine and cosine for the first and second daily harmonics. The real-first label is +1 and the reverse label −1. Minimize mean squared error plus 0.05 times squared coefficient norm with no added intercept. Freeze the coefficients and score the sign of the real-first margin. Absolute values at most 1e−10 earn half credit. Each pair counts once. The same readout takes six endpoint differences, all 90 raw readings or 15 signed areas from consecutive steps in the 6 unit-vector components as separate controls. The last was designed after seeing X3.

## Evidence

| Month | Blocks | Old | New | New without time | Endpoints | All raw | Areas |
|---|---|---|---|---|---|---|---|
| 2025-12 | 768 | 50.00% | 72.66% | 48.70% | 71.61% | 69.53% | 66.54% |
| 2026-03 | 768 | 50.00% | 60.81% | 55.73% | 69.92% | 66.15% | 62.37% |
| 2026-06 | 765 | 50.00% | 61.96% | 53.59% | 72.03% | 67.19% | 60.92% |
| 2026-09 | 749 | 50.00% | 67.29% | 51.94% | 83.31% | 78.91% | 56.74% |

All four periods cleared 60%. The new readout did not beat each of the three raw-input controls by at least 5 percentage points in every period. Training accuracy was 73.33% with new measurements and already 81.08% with endpoint differences. Without time of day no period reached 60%. The submitted measurements were not optimized specifically for classifying time direction.

**Quality and timing.** The same version 2-0-4 had two `good_quality_qf` masks. Initial extraction stopped when the 54 files from 2026 violated the mask assumption from the 18 files from 2025. No external scores had been calculated. We retained the original reader and wrote a compatible extractor. The supplementary strict check uses the original 33554431 and then each file's declaration, 25165823 in 2026. The difference is bit 8388608 for the inboard instrument shadow flag. Primary selection was unchanged. The last three columns use primary selection. Daily low and high refer to new-measurement classification accuracy. In the last column we shifted both reference phases below together and counted how many of 96 quarter-hour offsets gave a mean WD at least as negative, including zero. This sensitivity analysis was added after seeing the results.

| Month | Fixed mask blocks | Accuracy | File mask blocks | Accuracy | Day low | Day high | Offsets |
|---|---|---|---|---|---|---|---|
| 2025-12 | 541 | 76.34% | 541 | 76.34% | 68.75% | 85.42% | 3 |
| 2026-03 | 654 | 61.77% | 749 | 60.48% | 52.08% | 67.71% | 6 |
| 2026-06 | 635 | 66.14% | 746 | 62.33% | 56.25% | 66.67% | 9 |
| 2026-09 | 644 | 68.01% | 740 | 67.16% | 56.84% | 81.25% | 4 |

**A participant's prediction about turning.** X3 normalized each satellite's minute vectors to unit u with first differences times 1000 called d. Each satellite's score is 2 times the sum of adjacent step cross products projected on the intervening u, divided by the sum of squared lengths of both steps over all pairs plus 0.26. D is the first satellite's score minus the second, signed in EPN order. A constant and first daily harmonic fitted to each satellite's mean Hp at block midpoints on the first 3 days alone gave peak offsets of 29.691 and 277.386 minutes from 16 UTC. The two flags indicate whether the midpoint falls in the 360 minutes preceding each peak. Their difference is W. Only when W is nonzero did the author expect the satellite inside its window to score lower, giving negative WD. This can be tested in the natural order of real measurements alone.

| Month | W positive n | Its mean D | W negative n | Its mean D | Matches | Detrended matches | Mean WD | Detrended mean |
|---|---|---|---|---|---|---|---|---|
| 2025-12 | 136 | −0.1682 | 136 | 0.1880 | 202/272 | 197/272 | −0.1781 | −0.1866 |
| 2026-03 | 136 | −0.1353 | 136 | 0.0827 | 183/272 | 181/272 | −0.1090 | −0.1199 |
| 2026-06 | 136 | −0.1147 | 133 | 0.1681 | 187/269 | 183/269 | −0.1411 | −0.1496 |
| 2026-09 | 128 | −0.0323 | 131 | 0.1636 | 173/259 | 176/259 | −0.0987 | −0.1141 |

Both sides exceeded the minimum 20 cases and had the predicted mean signs in every period. There were 1978 inapplicable blocks. Mean WD was negative on 31 of 32 days. The day beginning 2026-03-22 had only 11/34 matches, averaging +0.12050 and still +0.10151 after removing the largest absolute term. Omitting any one day in turn left all period means negative. Several offsets performed at least as well. The selected timing is not uniquely identified.

After seeing external results I also evaluated the decomposition in X3's third note. Replace the projection normal by the unit mean direction and pad 14 steps to 16 samples. Let p weight total power of each opposing frequency pair by the sine and the original scale. Let r measure turning preference as power difference divided by total power. The product-difference identity splits the contrast at each frequency into mean weight times preference difference and mean preference times weight difference. These sum to WD under the new projection. Equal-weight terms were −0.14175, −0.09313, −0.11762 and −0.10145. Equal-preference terms were −0.03641, −0.01587, −0.02348 and +0.00272. The former were larger in absolute value each time. Subtracting fitted linear slopes by component while retaining block means still yielded 737/1072 sign matches. These further checks cannot identify a physical cause.

**The other five empirical expectations.** We took one part of each submission, with definitions fixed before acquisition. X1 allocates the excess of the top three planar angles over their overall mean to the second satellite before and after equalizing lengths. X2 contrasts adjacent steps with all step pairs for area residual and turning cosine, listing the two satellites in order. X4 compares the shear accumulation ratio following low and high past activity. X5 compares cancellation preference during 16 to 22 UTC and 22 to 01 UTC. X6 counts greater joint drawdown in forward order than in reverse over 20 to 04 UTC and 08 to 16 UTC. See `seasons.zh.md` for definitions and refutation conditions.

| Month | X1 share | Equal lengths | X2 area | X2 cosine | X4 low / high | X5 early / late | X6 intervals |
|---|---|---|---|---|---|---|---|
| 2025-12 | 71.25% | 53.35% | −0.0125 / −0.0255 | 0.0751 / 0.1176 | 1.624 / 0.757 | 0.072 / 0.057 | 176/256 / 60/256 |
| 2026-03 | 69.20% | 48.58% | −0.0224 / −0.0216 | 0.1034 / 0.0982 | 1.331 / 0.840 | 0.125 / 0.042 | 169/256 / 72/256 |
| 2026-06 | 57.37% | 41.19% | −0.0321 / −0.0359 | 0.1570 / 0.1763 | 2.184 / 1.088 | 0.198 / 0.017 | 185/256 / 64/256 |
| 2026-09 | 62.21% | 43.19% | −0.0201 / −0.0253 | 0.0772 / 0.1114 | 1.664 / 1.034 | 0.147 / 0.069 | 198/254 / 32/244 |

All periods showed majority contributions from the second satellite with smaller shares after equalization, negative area contrasts and positive cosine contrasts, higher accumulation following lower activity, higher early cancellation preference and drawdown fractions changing from over half to below half. The summaries share observations. Different formulas and an augmented least-squares fit with both orders checked all dates and all three selection rules. Maximum numerical difference in orientation margins was below 3e−12. We also reproduced 21 selected numbers in the original notes.

**Sources.** The original minute files are from NOAA/NESDIS NCEI [GOES-R magnetometers](https://www.ncei.noaa.gov/products/goes-r-magnetometer) and [SPOT](https://www.ncei.noaa.gov/cloud-access/space-weather-portal/help). All 72 license attributes permit unrestricted use and redistribution. The data attachments give the retained minute columns, source links and file digests. Training data come from [SWPC](https://www.spaceweather.gov/products/goes-magnetometer). See [NWS public-domain terms](https://www.weather.gov/disclaimer/). Study records and programs are released under CC BY 4.0. This unofficial research is unsuitable for operations.

| Use | Files |
|---|---|
| Plan and input verification | `guide.md`, `seasons.zh.md`, `seasons-lock.json`, `instruments.py`, `instruments.json`, `anchor.py` |
| Source inventory, retrieval times and extract provenance | `schedule.json`, `retrieval.json`, `extraction.json` |
| Original reader, metadata discrepancy and mask comparison | `supply.py`, `quality.zh.md`, `extract_l2.py`, `by_file.py`, `native.json` |
| One-minute extracts | `epn-202512.csv`, `epn-202603.csv`, `epn-202606.csv`, `epn-202609.csv` |
| Fixed algorithm, coefficients and in-sample results | `direction.py`, `frozen.json`, `scores-initial.csv` |
| Orientation results and standard-sample margins | `orientation.json`, `scores-202512.csv`, `scores-202603.csv`, `scores-202606.csv`, `scores-202609.csv` |
| Six empirical expectations, original checks and external results | `expectations.py`, `metrics-original.csv`, `check-notes.json`, `empirical.json`, `metrics-202512.csv`, `metrics-202603.csv`, `metrics-202606.csv`, `metrics-202609.csv` |
| Independent formulas, alternative fit and checks | `audit_season.py`, `independent.json` |
| Exploratory turning decomposition, detrending and time sensitivity | `rotation.py`, `rotation.json`, `timing.py`, `timing.json` |

## Uncertainties

Independent exploration refers to the order of materials in these sessions only. A related study by [Zolotukhina, Mager and Klimushkin (2008)](https://angeo.copernicus.org/articles/26/2053/2008/) compared opposite rotations at GOES 8 and 10 during a specific event. The paper is under CC BY 3.0. That event does not directly confirm this phase-window statistic. Comparing rotation itself cannot be claimed here as a first creation. We have neither audited training data nor exhausted the literature.

Anonymous scoring shows that some consequences can be distinguished numerically. The host still understood why to try reversal. Without a cue for choosing useful interventions, this approach cannot decide on its own what to ask. Original time labels were deliberately removed to test the information in short segments. Seasonal effects, product processing, channel timing and aliasing remain possible explanations. Consecutive windows are dependent. We infer no cognitive level or capability upper bound from these data.

## Open problems

Fresh sessions should analyze time direction before receiving either X3's finding or general advice after two autonomous submissions. Better alternatives or pre-lesson equivalents should be allowed to refute the need for instruction. We use the prior record's `arrow.zh.md` plan. This record gives no outcome for that experiment.
