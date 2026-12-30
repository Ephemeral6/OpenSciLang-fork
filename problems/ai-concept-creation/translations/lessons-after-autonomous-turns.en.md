# Six sessions already used turns before instruction and a correction by lesson recipients transferred across months

## Method

In `first-program-later-questions` X3 proposed using turns of the unit magnetic direction to determine time order. A satellite alone in the 6 hours before its Hp daily peak tended to show a lower turn score. The old 20 questions cannot distinguish whole reversals. Would new participants find related methods independently? Would a specific lesson help them carry a discovery to other observations? We followed the plan attached there, using the historical panels of `time-direction-without-labels` and the early submissions in `clock-and-turn-before-instruction`. The host knew X results and some prior results on these historical data.

The host and 6 fresh sessions used GPT-6 (Codex). Participants used high reasoning effort without inheriting this conversation. Each had local numerical tools, simulation, 2 rounds of real feedback and repeated invitations to challenge existing approaches and seek counterexamples. The rounds allowed about 24, 18 and 18 minutes, with early submission. Separation, including restrictions on the network, peers, delegation and other folders, was by instruction. GOES-19 and 18 magnetic readings from NOAA/NWS [SWPC](https://www.spaceweather.gov/products/goes-magnetometer) started at 16 UTC on 2026-12-22. The 3 deliveries had 465, 88 and 95 eligible dual-satellite blocks of 15 minutes. Each submission included a main and an alternative method. We documented prior operations after locking the first 2 rounds, then drew from the 20 balanced allocations. T received the X3 principle and G general advice of the same character count. Both received personal feedback and more data and could criticize the lesson.

Each version was fitted on forward data available by that round. It scored the forward and fully reversed clips with the same UTC start. A higher forward score earned 1, an absolute difference no greater than 1e−10 earned 0.5 and a loss earned 0. R used original clips. F subtracted each fitted slope times centered minute, retaining means, before reversal. The [NOAA/NESDIS NCEI](https://www.ncei.noaa.gov/products/goes-r-magnetometer) tests ran from 08 UTC on day 20 to 08 UTC on day 28 of 2025-12, 2026-03, 2026-06 and 2026-09, yielding 768, 768, 765 and 749 blocks with `b_quality=0` throughout for both satellites. We weighted blocks equally within each month and then months equally. The archive files permit unrestricted redistribution and use. See [NWS terms](https://www.weather.gov/disclaimer/) for SWPC. Product processing differs.

The primary comparison took the change in main F accuracy from version 2 to 3, averaging T minus averaging G. It required at least 5 percentage points, a positive difference in at least 3 months, a one-sided inclusive enumeration tail at most 1/20 and an R change contrast of at least −2 percentage points. We also checked whether at least 2 T participants went from at most 55% on F to at least 65% while implementing directional turns for the first time.

## Evidence

The table gives equally weighted monthly accuracies over 3050 blocks. Numerals indicate versions. Elapsed seconds include delivery and polling. We read and executed 18 programs. A repeat with another data reader, different detrending and reversed invocation order found no win, loss or tie disagreement in 223992 decisions including feedback. We recomputed the tails with rational arithmetic. In a fresh directory we restored all the programs and reproduced 5 files of controls, summaries and the single-satellite comparison byte for byte.

| Session | Text | Elapsed s | F1 % | F2 % | F3 % | Alternative F3 % | R2 % | R3 % |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Y1 | T | 3493 | 64.09 | 64.93 | 66.16 | 64.20 | 80.17 | 80.52 |
| Y2 | G | 3427 | 65.38 | 65.12 | 66.40 | 64.67 | 80.27 | 80.23 |
| Y3 | G | 3362 | 66.07 | 65.45 | 65.80 | 65.31 | 78.79 | 79.15 |
| Y4 | T | 3271 | 66.38 | 66.06 | 66.59 | 66.13 | 80.55 | 80.57 |
| Y5 | G | 3417 | 66.59 | 66.92 | 66.69 | 66.13 | 81.05 | 80.98 |
| Y6 | T | 3318 | 65.57 | 63.31 | 64.06 | 63.18 | 80.33 | 80.16 |

**The primary criterion failed.** F went from 64.77% to 65.60% for T and from 65.83% to 66.30% for G. From unrounded values the change contrast was +0.370 percentage points, with −0.911, +0.217, +2.440 and −0.267 by month and tail 5/20. The R contrast was −0.013 percentage points, tail 12/20. The F change contrast from first to second before assignment was −0.400 percentage points. No T met the numerical conditions for a rise from low accuracy. With round 3 training, endpoint differences with daily harmonics alone scored 75.78% on R and 49.67% on F. The X3 rule using the first 3 days for peaks and ties outside its domain scored 56.85% and 56.59%. All ties on the old questions yield 50%.

**What was already present when the lesson arrived?** The pre-draw reading in `pre-draw.zh.md` distinguished discussion, implementation and absence of evidence by participant. In the first round all 6 showed evidence of signed area, antisymmetric lag or a spectral counterpart. Y6 had explicit area in the alternative and report. Y4 and Y6 had estimated the two peaks of block-mean Hp. Y1, Y2 and Y6 had compared turns of the two satellites in the same window. We found no exact implementation of the complete exclusive-window formula in the first two rounds. In the third round Y1 used planar turns with smoothed timing, Y4 the exclusive spherical difference with refitted peaks and Y6 a planar and spherical mixture. Omitting the respective additions lowered F by 1.96, 0.46 and 0.88 percentage points, though R rose slightly for Y4 and Y6. G also introduced synchronous residuals, phase adjustment or spectral shrinkage. Removing a term answers a different question from assignment to a lesson.

We added a clock test after reading second drafts before assignment. Setting only the query time to zero or moving it forward by 6 or 12 hours gave maximum score change 0 across both tasks and orders for the second-round alternatives of Y3, Y4 and Y6. They inferred phase from readings. Their worst monthly F scores were 56.08%, 59.61% and 51.50%. Only the first two exceeded 55% every month. Setting training times to zero as well yielded maximum change 0.379 for Y3 and still 0 for the other two. Y3 used adjacency of training clips when fitting. The other 3 participants showed changes with query time alone.

**The recipients' objection transferred.** With exactly one satellite in its window the lesson used outside minus inside turn scores D. All three T participants tested I, the negated inside score alone. The host added this check after seeing third drafts, keeping peaks, examples and the individual turn formula fixed. On 237 development blocks D and I got 187 and 197 correct on F. On 1072 external blocks the monthly pairs were 197 versus 211, 181 versus 198, 183 versus 195 and 176 versus 176. I corrected 131 decisions and broke 88. Equally weighted F rose from 68.74% to 72.70%, meeting the added requirement of improvement in at least 3 months and on average. R rose from 69.46% to 72.43%. With outside weight 0.25 F was 71.69%, and the outside term alone scored 49.83%. These results apply to the eligible subset. The full primary result stands.

| Use | Files |
|---|---|
| Guide, source recovery and input digests | `guide.md`, `recover.py`, `parents.json`, `assemble.py`, `unpack.py`, `y-methods.json` |
| Plan, original prompts and both interventions | `arrow.zh.md`, `arrow-lock.json`, `arrow-inputs.json` |
| Second-round locks, assessment before drawing and assignment | `host-Y1-r2.json`, `pre-draw.zh.md`, `before-teaching.json`, `draw.json` |
| Three input periods, messages, notes and delivered programs | `train.csv`, `dev1.csv`, `dev2.csv`, `exchanges.json`, `notes.json`, `programs.txt`, `reviewed.json` |
| Historical scoring, controls, eligibility and assignment tests | `trials.py`, `batch.py`, `references.py`, `controls.json`, `judgment.py`, `comparison.json` |
| Session decisions by block | `results-Y1.json`, `results-Y2.json`, `results-Y3.json`, `results-Y4.json`, `results-Y5.json`, `results-Y6.json` |
| Reverse-order audit, alternative control formulas and score checks | `audit.py`, `checks-controls.json`, `checks-inference.json`, `checks-Y1.json`, `checks-Y2.json`, `checks-Y3.json`, `checks-Y4.json`, `checks-Y5.json`, `checks-Y6.json` |
| Self-proposed internal phase and clock interventions | `no-time.zh.md`, `no_time.py`, `no-time.json` |
| Recipients' objection and independent scoring | `single-star.zh.md`, `single_star.py`, `single-star.json` |
| Next commitment on a post-peak pattern proposed by a participant | `after-peak.zh.md` |

## Uncertainties

Common priors, finite time, repeated use of the same data and 6 sessions cannot determine an ability ceiling. The host did not audit every tool action, compute budget or learning history, or reproduce every reported exploration. Both arms shared feedback and new data. We selected the objection after seeing submissions and already knew historical D scores. An internal clock could recover a familiar daily cycle. Product filtering, channel delays or coordinates could also yield the cross-month ordering signal. The study supports the ability to propose testable revisions when applying and criticizing a principle. It does not establish a need for direct teaching.

## Open problems

Y6 also proposed a bias in the Hn projection during the 2 hours after the peak which could be missed by retaining directions and equalizing lengths. The lesson suggested exploring projections but did not ask about this window or intervention. `after-peak.zh.md` fixes falsification criteria for 8 days each of months 1, 4, 7 and 10 of 2026 and a stricter test preserving means and slopes. These archives had not been obtained before submission. Can the distinction survive and does the bias appear in new observations?
