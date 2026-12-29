# Checking the six largest disagreements gets most winners right but cannot rule out a reversal for any pair

## Method

Suppose an evaluator cannot understand two proposed concepts and can only ask them for numerical predictions on the same events. How many actual outcomes must be checked to establish which is more accurate? This tests a consequence without identifying who invented the idea.

I had seen the complete results of [question-before-principle](question-before-principle.md) and a local blind evaluation that selected 6 dates. This is retrospective. The forecast comparison uses only the earlier `results.json`, without the judges' selections, candidate code or teaching notes. I took 8 forecast columns for the same outcome, comprising revised P1, P3, H1–H4, the validation-selected ridge RIDGE and the last-row kernel average ROW. The outcome is average height above the within-window running minimum of monthly 50 hPa zonal wind at Singapore A or Kuching B over complete 2014–2025 windows, 139 and 80 respectively. The original study evaluated mean squared error. Here I ask a separate question about mean absolute error, leaving the original scores intact.

**Only forecasts and queried outcomes are known.** For window $i$ let the forecasts be $f_i,g_i$, disagreement $d_i=|f_i-g_i|$ and actual advantage $s_i=|g_i-y_i|-|f_i-y_i|$. A positive sum favors the former. Let $Q$ be the inspected set and $U$ the rest. If each uninspected outcome may be any real value separately, the exact interval for total advantage is

$$
[\sum_{i\in Q}s_i-\sum_{i\in U}d_i,\quad \sum_{i\in Q}s_i+\sum_{i\in U}d_i].
$$

The triangle inequality gives the bounds. Setting every unseen outcome to its $g_i$ or $f_i$ gives the endpoints and continuity gives intermediate values. Checking the largest disagreements first minimizes interval width at every step. Even choosing the next query based on previous answers cannot yield a narrower interval along any path with the same number of queries. Under squared loss the difference is affine in the outcome. If any unqueried forecasts differ, no finite two-sided bounds exist under the same unrestricted assumption.

**Once outcomes are known we can bound inspection cost from below.** Call the actual winner $f$. The lower endpoint starts at $-\sum_i d_i$ and each inspection adds $d_i+s_i\ge0$. Sorting by this increment in hindsight, the first prefix making the bound strictly positive gives the smallest size among all sufficient inspection sets for this realized panel. Zero still permits a tie. This lower bound uses truth unavailable to a live evaluator. Largest disagreement minimizes width but need not decide the winner fastest. Earlier months break ties in disagreement. Values are rounded to the nearest $10^{-6}$ m/s with ties to even.

## Evidence

Select windows separately for each pair. The naive vote after 6 checks compares total absolute errors on just those points. Certification requires the entire interval to lie strictly on one side of zero.

| Site | Right from 6 /28 | Certified from 6 /28 | Median checks by gap | Chronological | Median hindsight minimum | Easiest pair in hindsight |
|---|---:|---:|---:|---:|---:|---:|
| Singapore A | 22 | 0 | 48 | 99.5 | 35.5 | 15 |
| Kuching B | 23 | 0 | 33 | 62.5 | 23 | 15 |

- Even selecting after seeing all answers, no pair at either site could be certified with 6 checks. When sharing queries across all candidates in descending order of forecast range per window, H4 was certified as overall winner after 118 and 42 checks respectively. I make no optimality claim for this shared order. At each site 3 pairs reverse order between mean absolute and mean squared errors.
- In Singapore H4 and ROW had mean absolute errors of 1.8915 and 1.9241 m/s. The 6 largest disagreements favored ROW, with H4 incurring 21.1144 m/s more total error. By this order 86 checks were needed to certify H4, with an ex post minimum of 58. Corresponding numbers for Kuching were 30 and 21.
- When outcomes are known to be nonnegative, evaluate the extremes at zero and above both forecasts and sort by interval width. Median counts fall to 43 and 29. Taking every 6th month avoids direct overlap of outcomes but changes the population compared. Across 6 starting offsets the winner at A varies among H3, H4, P3 and ROW.

**The underlying months constrain adjacent answers.** Free completion window by window can violate the measurement formula. In a separate retrospective stress test I fixed all original months covered by each pair's 6 largest disagreements. Other months could vary continuously within $h$ m/s of their observed values, clipped to the station's observed range for the period. Missing months stayed missing. Every window had to use the same value for a given month. Forecast columns were fixed. Here we also know approximate centers for all unchecked months, much more information than just 6 answers.

For one window take the upper endpoint on the first row and then clamp the current running minimum to each successive monthly interval. This attains the minimum of the upper endpoints so far as the running minimum and simultaneously minimizes each recovery term. The maximum average recovery is attained at a vertex because each term is the maximum of affine functions and their average is convex. Enumerate up to $2^6$ vertices. The loss difference on one window is monotone in the outcome, so a positive sum of individual worst advantages guarantees a win with shared months too.

Conversely, try each observed monthly value and its two endpoints. Use the last 5 monthly choices as state. Each new month settles the newly complete window. Retain the path of smallest cumulative advantage at each identical suffix. Future increments depend only on that suffix, so backtracking finds a minimum on this discrete subset. A strictly reversing path gives a concrete counterexample in the continuous range. I marked the gap between these two tests unresolved.

| Monthly bound in m/s | A guaranteed / unresolved / reversed | B guaranteed / unresolved / reversed |
|---:|---:|---:|
| 0.5 | 24 / 1 / 3 | 22 / 1 / 5 |
| 1 | 19 / 0 / 9 | 17 / 1 / 10 |
| 2 | 9 / 3 / 16 | 12 / 3 / 13 |
| 4 | 0 / 5 / 23 | 6 / 3 / 19 |

For example, at $h=0.5$, H4's total advantage over ROW at A can change from +4.538716 to −5.759794 m/s. At B it remains at least +8.696685 m/s. The evaluator's additional constraints change what can be certified.

**Replay.** Run the following commands in the attachment directory with Python 3.12.3 and NumPy 2.5.5. Preserve relative repository paths. The new filenames leave the archives intact.

```sh
python -B bound.py --out fresh.json
python -B coupled.py --out paths.json
python -B enclose.py --finite fresh.json --perturb paths.json --out boxes.json
python -B controls.py --finite fresh.json
```

`bound.py` and `finite.json` give pairwise inspection counts and grouped results. `coupled.py` and `perturb.json` record monthly paths with month 1 of 1990 at index 0 and offsets in $10^{-8}$ m/s. `enclose.py` and `interval.json` compute separate bounds, rescore all 224 perturbation results directly and check locked months. `controls.py` checks small exhaustive cases, ties, exchanging winners and original precision. Restoring original decimals changed no winner, gap-first or chronological certification cost, hindsight minimum or choice of the first 6 points. The monthly tables come from the CC BY 4.0 derived records [qbo-singapore-layer-lead](https://github.com/ai-native-research/OpenSciLang/blob/main/problems/qbo-disruptions/entries/qbo-singapore-layer-lead.md) and [qbo-igra-paired-days](https://github.com/ai-native-research/OpenSciLang/blob/main/problems/qbo-disruptions/entries/qbo-igra-paired-days.md), subject to their stated attribution and source terms.

## Uncertainties

This compares a finite panel of fixed forecasts. Separate completion per window admits sequences that need not be real wind fields. The monthly stress test neither reruns forecasters that depend on historical winds nor maintains physical relationships with other pressure levels. The radii are sensitivity parameters without calibration to instrument error. I make no sampling significance claim. The evaluator must still specify observations, measurement and preference. Cognitive changes without testable consequences, or histories with identical behavior but different knowledge sources, can escape this approach.

## Open problems

Does the measurement definition itself suggest the principle to free explorers? `design.zh.md` is a local plan for a new 6-session study. `new_lock.json` fixes the digests of the plan, random allocation, prompts and inputs. All conditions receive the same 223 historical labels. Extra information is either absent, a question description or that description plus the principle. The plan preceded dispatch. Sessions were already under way when these digests were published. This record reports no new session scores.
