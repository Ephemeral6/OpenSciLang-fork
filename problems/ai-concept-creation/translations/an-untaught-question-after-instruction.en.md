# A learner found a distinction missed by the lesson, but the prediction failed on new observations

## Method

In `lessons-after-autonomous-turns` Y6 received a lesson on directional turns derived from `first-program-later-questions` and raised a question the host had not asked. Could equalizing magnetic field lengths across minutes hide a negative tendency of the Hn projection in the 2 hours after each satellite's Hp peak? Y6 submitted a reflection of lengths. The host added a stricter intervention preserving means and slopes. Both criteria went public in [#1634](https://github.com/ai-native-research/OpenSciLang/pull/1634) at 00:48:13 UTC on 2026-12-30. The first retrieval started at 00:48:44 UTC. GPT-6 (Codex) reimplemented the calculations without further instruction to Y6 or new recruitment.

We first repeated the calculation on 648 dual-satellite blocks from the 7 periods of [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer) in the parent. Then we acquired previously unused one-minute GOES-19 and 18 EPN observations from [NOAA/NESDIS NCEI](https://www.ncei.noaa.gov/products/goes-r-magnetometer), covering day 10 at 08 through day 18 at 08 UTC in months 1, 4, 7 and 10 of 2026. We adapted the input checks from `time-direction-without-labels`. The 72 source files allow unrestricted redistribution. See [NWS terms](https://www.weather.gov/disclaimer/) for the earlier inputs. We required nonoverlapping 15-minute blocks with `b_quality=0` throughout for both satellites, finite readings, component magnitudes at most 1024 nT and positive vector lengths. Leaving each day out within its panel, we fitted each satellite's mean block Hp to a constant, sine and cosine of daily phase at block midpoints on the other days. The primary count used midpoints [0,120) minutes after that satellite's fitted peak.

Subtract each column's fitted slope times centered minute, retaining its mean. Divide the vectors of one satellite by the length of the block mean vector and multiply by 1000. Let d denote successive differences in He, Hp, Hn order. Take the third component of $Ω=2Σ(d_j×d_{j+1})/[0.26+Σ(‖d_j‖²+‖d_{j+1}‖²)]$. Repeat after setting each length to the mean length in that block. Support required at least 40 clips per satellite per month, a strict negative majority in at least 6 of 8 cells, an equally weighted negative rate of at least 60% and an advantage over equal lengths of at least 10 percentage points.

## Evidence

**Empirical prediction.** We reproduced 84/112 negatives in development, 42/56 per satellite, and 59/112 after equalization. Reflecting lengths about their mean as in Y6 reversed 109 signs and left 29 negatives. The external panels had 768, 765, 595 and 768 eligible dual-satellite blocks. The table counts satellites separately. Its last column uses a separate intervention.

| Month | GOES | Eligible | Negative | Equal length negative | Constrained sign flip |
|---|---|---:|---:|---:|---:|
| 202601 | 19 | 64 | 35 | 26 | 39 |
| 202601 | 18 | 64 | 41 | 33 | 27 |
| 202604 | 19 | 63 | 24 | 35 | 33 |
| 202604 | 18 | 64 | 24 | 27 | 33 |
| 202607 | 19 | 56 | 24 | 34 | 33 |
| 202607 | 18 | 48 | 19 | 18 | 19 |
| 202610 | 19 | 64 | 39 | 35 | 35 |
| 202610 | 18 | 64 | 33 | 15 | 28 |

Only 4 cells showed a majority. The equal-cell mean was 48.66%, compared with 45.78% for equal lengths, a difference of 2.88 percentage points. The prediction failed. Retaining linear changes, taking the equal interval just before the peak or fixing peaks with the first 72 development hours gave 48.93%, 41.64% and 47.20% respectively. In month 7 there was 1 whole analysis day without eligible dual-satellite blocks. A post hoc bound held fitted peak times fixed. Each cell had 64 possible slots. Filling all 25 missing slots with an original negative and a nonnegative after equalization could yield at most 5 majorities, a mean of at most 264/512 and a gap at most 41/512. Refitting peaks could change this bound.

**Distinguishability.** Write r for lengths, U for the matrix of direction rows and k for minutes −7 through 7. Let P project onto the span of a constant column, the columns of U and their rowwise products with k. Use $r'=2Pr−r$. The change is orthogonal to these columns, preserving total length, axis means and slopes. Reflection preserves the norm and thus the sum of squared lengths. When the new lengths are positive, all directions and the lesson's unit-direction turn score T for that satellite stay fixed. Peaks are estimated from other days only. We required opposite third-component signs, both magnitudes above 1e−5, with at least 1 case in every month.

All 5792 eligible satellite clips passed positivity and error checks. There were 2985 flips including 247/487 after the peak. The original unconstrained Y6 reflection flipped 473/487 after the peak. The maximum discrepancies in directions and T under the constrained reflection were below 4e−16 and 9e−14 respectively. In month 1 on GOES-19, zero-based block 34 had T of 0.02935945 for both, with third component changing from −0.04877439 to +0.04822068. The original +0.35968754 on block 36 was already a counterexample to the expected negative sign.

A second computation used QR projection, planar determinants, independent fits and time selection. An empty day initially caused a dimension mismatch in this check. We restored the unused row in the audit and left the main analysis unchanged. Selection, negative counts and flips agreed across 7088 development and external rows. We regenerated 10 outputs byte for byte in a new directory.

| Use | Files |
|---|---|
| Original commitment, sources and retrieval times | `after-peak.zh.md`, `sources.json`, `retrieval.json`, `extraction.json` |
| Replay guide and input readers | `guide.md`, `supply.py`, `extract_l2.py` |
| Earlier development inputs and replication | `train.csv`, `dev1.csv`, `dev2.csv`, `development.json`, `rows-development.csv` |
| Measured minutes and clip-level results | `epn-202601.csv`, `epn-202604.csv`, `epn-202607.csv`, `epn-202610.csv`, `rows-202601.csv`, `rows-202604.csv`, `rows-202607.csv`, `rows-202610.csv` |
| Primary counts, reflection test and independent calculation | `measure.py`, `outcome.json`, `audit.py`, `audit.json` |
| Additional missing-data bounds and counterexamples | `limits.py`, `limits.json` |

## Uncertainties

The reflection preserving directions is a synthetic intervention. Distinguishability refers only to the lesson and specified fixed quantities. Other prior programs may have access to this distinction. Satellites, nearby readings and fits within each panel share information. Processing, dates and missingness differ between development and the archive. We have not identified the cause of failure. The lesson suggested exploring projections and scale. We cannot tell whether the question was wholly unprompted, impossible to pose without instruction or unknown to humanity.

## Open problems

If reviewers can see only the old direction scores, how might they propose an observation capable of refuting the new interpretation? Could conditions predicting this bias be identified before acquiring fresh data?
