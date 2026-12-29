# Both sessions without the formula recovered it. Three sessions later proposed the same new question

## Method

In [question-before-principle](question-before-principle.md), free explorers saw the question proposed by an earlier participant. Had its wording already taught them the principle? I separated specifying the measurement, explaining a forecasting principle and proposing a new question.

**Information assignment.** Using the earlier anonymous observations, 6 fresh sessions received 240 rows of 5 channels in common units and the same 223 numerical labels. All knew the goal was to use 12 past rows to predict a scalar on the next 6 rows. Those future rows were visible in training. Location, dates and channel identities were withheld. Assignment was shuffled within blocks of 3.

- N, S2 and S6, received only the numbers and interface.
- Q, S1 and S4, additionally received the measurement definition and motivation from the earlier P1.
- T, S3 and S5, also received its principle card. It suggested considering time spent low, how far the leading channels had risen from their troughs and how much room for recovery remained at the receiving end.

Each submitted a measurement function, a forecast from history, a comparison removing a key method, another self-chosen future quantity and a grouping of histories. All were explicitly encouraged to break their explanatory frameworks and could repeatedly use local Python, NumPy, self-built tools and simulations within their rooms. Other rooms, project access and network use were prohibited. The model was GPT-6, inherited Codex configuration, `high`, without the host conversation. Dispatch was near 20:48 Beijing time on 2026-12-29 with initial submissions due by 21:04. Each received one aggregate error report for the same development period and about 8 minutes to revise. Send-to-receipt intervals were 647–836 and 331–467 seconds including polling. Everyone completed both opportunities by the deadlines. Nobody was replaced. This cannot establish that search was exhaustive.

**Planned assessment.** [blind-consequence-cost](blind-consequence-cost.md) preserves the local plan written before dispatch and the commitments published during the first round. The host knew the earlier study's outcomes. Training used Singapore 1990–2009, with feedback once on 43 windows from 2010–2013. A covers 139 windows in Singapore in 2014–2025 and B covers 80 complete windows at Kuching in the same years. C separately covers 6 Singapore windows in months 1–11 of 2026. The host had seen C observations. They were withheld during revision.

The original quantity $Y$ is the average of each future first-column reading minus the running minimum within that window. Maximum absolute error had to be at most $10^{-7}$ on A and B, their time reversals, shifts of all readings by 7, scaling by 1.5 and a circular shift of columns one step to the right. I scored prediction by mean squared error (MSE) against the actual $Y$, averaging the two individual MSEs per condition. Revision was primary. An advantage required at least 10% at both sites, agreement in direction in both blocks, and at least 5% improvement over the better of ridge and the last-row kernel average. I locked all formal programs before computing held-out performance.

## Evidence

**Recovering the formula without prose.** Both N participants wrote the running-minimum formula in their first submissions. All 1095 inputs per participant matched across 219 natural windows at the two sites and 4 additional transformations. The other sessions passed too. The N programs used distance above the trough in leading channels and progress at the receiving end to distinguish an approaching recovery from one already spent. S2 retained part of the recent trough depth after a tentative bounce. S6 modeled stages of recovery in different channels. Both did this before receiving the principle card.

Both noticed that $60Y$ is almost integral. Its maximum distance from an integer was about $2.01\times10^{-11}$, consistent with averaging 6 readings on a 0.1 grid. Recomputing the 223 labels after the experiment, a fixed first-value reference matched only 97, the whole-window minimum 55 and summed positive increments divided by 6 matched 79. Even with integer-rounded labels these alternatives were compatible with only 169, 89 and 130 rounding intervals respectively. I did not retest model discovery on rounded inputs.

**Understanding the measurement does not guarantee choosing the better method.** Forecast MSE is in $(\mathrm{m/s})^2$. The last column uses the better ordinary predictor per site.

| Version and site | N numbers | Q with question | T with principle | Ordinary |
|---|---:|---:|---:|---:|
| Initial A | 14.973 | 14.324 | 15.104 | 12.101 |
| Initial B | 17.829 | 18.604 | 17.386 | 18.961 |
| Revised A | 16.099 | 11.613 | 15.010 | 12.101 |
| Revised B | 19.168 | 17.303 | 18.331 | 18.961 |
| Revised C | 40.566 | 45.826 | 50.639 | 43.519 |

- None of the three comparisons passed in either round. Revised Q improved over N by 27.86% at A and 9.73% at B. Q improved over the ordinary method by just 4.03% at A. At B the two paired gains were −6.02% and +23.26%. T had 29.25% and 5.94% more error than Q and 6.76% and 4.37% less than N. Using origins available at both sites reduced Q's advantage over N at A to 19.33%. Excluding every B window with history or future touching a consecutive 12-month block, one block at a time, gave Q gains from −5.02% to +20.33%. Splitting by origin modulo 6 gave reversals at both sites.
- Seeing development error of 24.219 for its hand-built rule and just 11.465 for its ablation, S4 promoted the ablation to the main method. A fell from 16.991 to 10.851 and B from 18.591 to 15.828. C instead rose from 24.701 to 44.273. The participant rejected its own more interpretable rule, a decision that could still fail in a new period.
- The revised primary methods of S2, S3, S5 and S6 lost to their respective revised comparisons at both A and B. Post hoc I simply took whichever of the two initial methods had lower feedback error. Relative to the mean of the 6 participants' revisions, error fell by 3.75%, 5.17% and 11.62% at A, B and C. I tried this diagnostic after seeing results. The comparison methods varied in strength.
- Initial self-chosen auxiliary consequences required at least 5 windows per group at each site, a group difference of at least half a training standard deviation and exclusion of affine transformations of the original quantity. All 6 passed. S1, S2 and S4 happened to choose the same difference between the mean of the last two months and that of the first two in column one. Success on self-selected questions cannot rank creativity.

**A new round of question choice.** Only after locking their own formal revision did participants each receive the same P1 card and 12 anonymous observations spanning 2025-12 to 2026-11. Observed additional time was 192–262 seconds. Skipping the unavailable 2026-12 reading, each chose a question distinct from earlier measures and falsifiable by actual observations for months 1–6 of 2027. No one specified persistence at high levels as a target. This stage is outside the main comparison.

S2, S3 and S4, one from each condition, all asked how high a level at least two near-end channels could maintain in every month. Take the within-month median of the first three columns, then the minimum $M$ over 6 months. The qualifying pair may change. All predicted 9.1 m/s from the same 8 training episodes, so these forecasts cannot count as independent evidence. A small recovery can accompany either a high plateau or a deep fall.

Afterward I searched A for pairs of nonoverlapping future windows of 6 months with equal positive original outcomes. Among 12 pairs, the following had the largest difference in $M$. Summing integer tenths gives $57/60=0.95$ m/s for both original outcomes.

| Period | Monthly first-column readings, m/s | Original | New |
|---|---|---:|---:|
| 2019, months 3–8 | 7.9, 8.5, 10.8, 8.9, 8.7, 8.3 | 0.95 | 8.3 |
| 2020, months 2–7 | −1.7, −5.3, −15.8, −18.9, −22.6, −16.9 | 0.95 | −23.7 |

This establishes a distinction missed by the original quantity. A simple mean also separates these windows, so the new principle has no demonstrated monopoly on this distinction.

I also checked historical episodes post hoc using the alignment from S2 and S4. The first column went from negative to 4 consecutive nonnegative months at the end of a 12-row history. Skip 1 month and evaluate the next 6. There were 6 occurrences in A and 4 in B. Predicting 9.1 gave mean absolute errors of 8.77 and 11.11, below 13.93 and 13.40 for the unconditional training median but above 8.03 and 10.17 for a simple last-row kernel average. At both ±2 and ±3 there were only 3 and 2 hits respectively. Convergence on a question does not guarantee skill in answering it.

## Uncertainties

The numerical condition already gave time alignment, dense labels and 12 decimal places. Recovering the quantity without prose does not establish invention without any target cues. Both blocks used one model family with only two participants per condition. Training history, exact serving version, sampling settings, compute and isolation could not be independently verified. Shared materials, model priors and a salient recent transition could all drive convergence. The sites share atmospheric dynamics and windows overlap. I draw no population significance or general ability ceiling conclusion. Internal exploration and simulation results are self-reports and were not individually checked.

**Replay materials.** See `guide.md`. The files `allocation.json`, `prompts.json` and `exchanges.json` record conditions, prompts, feedback and timing with private directories masked. `unpack.py` checks submissions in `packet.json` against `approved.json`. The programs `trial.py` and `evaluate.py` produce `scores.json`. The checker `check.py` recomputes the outcome and ordinary comparators and reverses calls for 3216 program windows. See `choice.py` and `choices.json` for post hoc selection and rounding, `historical-note.md`, `retrospective.py` and `anchors.json` for the retrospective test, and `crosscheck.py` and `pair.json` for checking the new quantities, selection results and paired windows. I rebuilt the results in a separate copy.

Historical inputs are CC BY 4.0 derived tables from [qbo-singapore-layer-lead](https://github.com/ai-native-research/OpenSciLang/blob/main/problems/qbo-disruptions/entries/qbo-singapore-layer-lead.md) and [qbo-igra-paired-days](https://github.com/ai-native-research/OpenSciLang/blob/main/problems/qbo-disruptions/entries/qbo-igra-paired-days.md). See the replay guide for upstream terms. The channels are monthly zonal wind at 50, 45, 40, 35 and 30 hPa.

## Open problems

**The prospective outcomes remain unknown.** See `forward-plan.zh.md` and `later.csv` for the supplementary plan and input. Later readings are from the [KIT monthly table](https://www.atmohub.kit.edu/data/singapore2026.dat). Point forecasts and tolerances for the new quantities are in m/s.

| Session | Target | Forecast | Tolerance |
|---|---|---:|---:|
| S1 | Minimum monthly mean of the first two columns | 8.85 | 2.5 |
| S2, S3, S4 | $M$ | 9.1 | 2, 3, 3 |
| S5, S6 | Median across columns of each column's second-smallest value | 8.5 | 2, 2.5 |

`forecasts.json` preserves both sets of forecasts. `pending.json` includes the median over 235 consecutive training windows as a reference. When all five columns are complete for months 1–6 of 2027, compare absolute errors and individual tolerances using `forward.py`. Leave incomplete outcomes unresolved. Future work should test whether useful new questions arise without dense labels and whether feedback can reliably help agents discard their own mistaken explanations.
