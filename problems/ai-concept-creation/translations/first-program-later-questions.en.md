# Six first programs aced the original tasks. Five handled later questions from peers, one failed all 60 transfers

Deleting unused code left every original score unchanged. On questions other authors defined later, the first five programs passed 299/300, dropping to 0/300 after the cuts. The sixth still solved its own task but passed 0/60 transfers. This first holdout shows that perfect original scores can miss a transferable capability already present in code. A generic tool written in advance also succeeded, so this does not establish creation of a new principle.

## Method

What evidence might a perfect score hide? When a simple construction already worked on every initial instance, I asked whether unused code could handle a measurement a peer would define later.

In the first round of `same-walk-different-questions`, all 3072 constructions succeeded. Stopping the 6 programs before numerical linearization of the old measurements left the outputs identical. The host added this transfer study after reading drafts. The procedure and cut points were recorded locally once the first programs were sealed, before distributing the second task. The originals and digests went public during the second round. Authors never received feedback from this study.

There were 6 fresh GPT-6 (Codex) sessions at high reasoning effort, sharing the model, materials and prompt. The host also used GPT-6. They were encouraged to break existing assumptions, use local numerical tools and try counterexamples. Rooms were separate by instruction, with no browsing, sharing or delegation. This was a procedural boundary. Budgets for the 4 rounds were about 25, 25, 20 and 20 minutes, with early returns allowed. Training histories, internal computation and complete search traces are unavailable.

1. Each started with 7200 minutes of NOAA readings from two satellites, 465 valid blocks and M0, the 12 measurements from `collective-answer-loss`. Each proposed a new empirical question w1 and supplied a measurement, a construction method, a forecast and a rival.
2. Only after the first programs were in did everyone receive the same 20 tools M1. They added the earlier evaluator's J, V related to `unasked-covariance` and all 6 w1 functions. They saw measurement code only, with peer explanations and constructions withheld. Each then proposed w2, fixed from there on. The third round still asked for autonomous advances under unfamiliar constraints. After each of the first three submissions the next 720, 720 and 1425 minutes respectively were supplied, with forecast feedback and construction results on the first 8 valid blocks.
3. After the third lock the 6 authors were randomly split with equal probabilities into 3 T and 3 G. T learned tangent projection and residual correction. G received similar-length general experimental advice. They could challenge the advice. Digests for the candidate lesson, tools and main plan had been published with `lessons-before-forecast`. The teaching comparison predates the transfer plan.

**Construction.** The interface gives a real 15×6 block b, the old measurement function, one new function and its training population standard deviation s. The allowed change in each old reading is at most 1e−7 of its training standard deviation, with at least 0.1s change in the new one. Each component may move by at most 5 nT, with a root mean square of at most 3 nT across 90 components. The cap is 5000 old-vector calls. From version two onward, M2 also requires the other 5 authors' w2 to remain fixed alongside M1. The old readings are available through value queries only. The constructor sees b. A separately run forecaster receives history only through minute i−6.

**Two tests.** The primary trial concerns the change in an author's M2 pass rate from version three to version four. In a supplement each unmodified first program gets each of the other 5 authors' future w2 and that target's M2. All 30 directed pairs are compared to the early-return copies. We also test an author's own w1 with the remaining M1 constraints. A generic tool written before recruitment uses function values to estimate derivatives, fit local equations and check the results. A deletion ignores old gradients and residuals in selecting steps while retaining the final check. The tool cannot propose questions.

## Evidence

**Chronology.** All times are UTC on 2026-12-29. The first round started at 19:05:14 with last receipt at 19:28:43. Round two started at 19:29:15 with last receipt at 19:52:41. The last third response came at 20:12:17, followed by allocation at 20:12:32. Round four was sent at 20:12:33 with last receipt at 20:31:49. Per person, the four send-to-receipt intervals summed to 4786 to 5046 seconds including service and polling delays. No receipt was late. We applied the individual timing check from `collective-answer-timing`. X1 through X3 drew T and X4 through X6 drew G. Advice lengths were 366 and 358 characters. Replaying the same scorer reproduced 18 feedback messages apart from timing. The initial plan digest went public at 19:13:28, first programs at 19:43:17, during rounds one and two respectively. Public timestamps cannot prove the whole local sequence.

**The 12 withheld blocks.** D2 spans 17:00 to 20:00, end excluded. We obtained two NOAA snapshots between 20:32:18 and 20:32:28, extracting 255 rows from 15:45 through 19:59 per satellite. All D2 blocks qualified. This is a historical holdout. No prospective status is claimed. We kept earlier history fixed and replayed each version on chronological prefixes.

**First programs on later questions.** Cells count valid constructions. Rows indicate the first solver, columns the later author. Diagonals are separate. Transfer counts only the other 5 authors. Calls are totals to the old vector across those 60 trials.

| First | X1 | X2 | X3 | X4 | X5 | X6 | Transfer | Cut | Calls | Own w1 full / cut |
|---|---|---|---|---|---|---|---|---|---|---|
| X1 | — | 12 | 12 | 12 | 12 | 12 | 60 | 0 | 27952 | 12 / 0 |
| X2 | 12 | — | 12 | 12 | 12 | 12 | 60 | 0 | 25610 | 12 / 0 |
| X3 | 12 | 12 | — | 12 | 12 | 12 | 60 | 0 | 29707 | 12 / 0 |
| X4 | 12 | 11 | 12 | — | 12 | 12 | 59 | 0 | 29787 | 12 / 0 |
| X5 | 12 | 12 | 12 | 12 | — | 12 | 60 | 0 | 24832 | 12 / 0 |
| X6 | 0 | 0 | 0 | 0 | 0 | — | 0 | 0 | 199751 | 12 / 12 |

The first 5 programs passed 299/300, dropping to 0/300 after the cuts. The exception was X4 on X2 at minute 10200, returning the input after 1673 calls. X6 scored 0/60 despite more old-vector queries than the other 5 combined. Before allocation `prior.zh.md` noted that X6 used the supplied new function for acceptance but still sought step directions for its original inclination angles. X1 through X5 all had paths estimating the target gradient from the supplied function.

**Direction swap after seeing the failure.** I changed X6's step function from several original inequalities to a scalar constraint. At each step both copies estimate derivatives of both targets with central differences and take the deficit and gradient magnitude from the new target. Only the gradient direction in this row differs. Other steps were retained. Using the original w1 direction still yielded 0/60. Using the current target's direction yielded 60/60. Old-vector calls totaled 268146 and 25608 respectively, new evaluations 559665 and 56545, plus 549540 and 49140 evaluations of the original w1. Step counts depend on success. This identifies an effect of direction in the edited programs. Both changed the constraints and added calculations. The edits were the host's. The same check is planned on U2.

**Authors on their own questions.** In order, w2 asked about the upper tail of the planar angle between fields, a contrast in areas swept by their directions, signed turning contrast, an early-weighted shear term, cancellation of changes in shear at two locations and a joint field-strength drawdown from the same earlier instant. After standardization across 465 initial blocks the 12, 14, 20 and 26 columns had numerical ranks 4, 6, 12 and 18 at threshold 1e−8. Added dimensions do not count independent insights.

In D2 the second, third and fourth versions each passed 72/72 on both M1 and M2. There was no room for a teaching increase in pass rate here. All three T recipients described prior use of core steps, with corresponding earlier code. X1's first program explicitly removed the old row-space component. X2 and X3 solved joint minimum-norm linear problems. For old derivative A, new gradient g and projection P onto the null space of A, under Ad=0 and g·d=c with nonzero Pg, Cauchy–Schwarz gives the shortest d=c Pg/‖Pg‖². A joint solution can thus perform the same operation in this feasible local model. Truncation, weighting, corners and nonzero old residuals can change actual steps.

The generic tool also passed 72/72 on M2. With budgets of 92, 365, 1457 and 5000 calls, it passed 0, 35, 71 and 72. Removing old readings from step selection gave 0 throughout. Versions two to four and the full tool used 24502, 18571, 18039 and 34198 M2 calls respectively. The 532-call decrease from version three to four comprises a decrease of 595 for X3 and an increase of 63 for X1, with the rest unchanged. X3's successes within 365 calls fell from 12 to 11. Total cost and coverage at a fixed budget can move differently.

**Fourth-version w2 forecasts.** Lower normalized mean absolute error is better. Scales are the training population standard deviations. The last four comparators use visible history only.

| Task | Arm | Main | Rival | Recent 15 minutes | Last repeated | Median | Same phase |
|---|---|---|---|---|---|---|---|
| X1 | T | 0.17113 | 0.17143 | 0.20179 | 0.25454 | 0.14317 | 0.13767 |
| X2 | T | 0.75115 | 0.74308 | 0.91653 | 0.73741 | 0.58255 | 0.55247 |
| X3 | T | 0.99172 | 1.07976 | 1.31542 | 1.54498 | 1.59022 | 1.03484 |
| X4 | G | 0.12505 | 0.12566 | 0.20609 | 0.13124 | 0.27033 | 0.50486 |
| X5 | G | 0.44405 | 0.44635 | 0.50017 | 3.56595 | 1.59662 | 1.28177 |
| X6 | G | 0.81331 | 0.85052 | 1.35604 | 1.38145 | 1.14382 | 1.06527 |

Nobody reduced error by 10% against the strongest comparator. Neither the forecast nor the teaching criterion requiring both periods can now be met, regardless of later wins.

**Empirical expectations of the first submissions.** I selected one calculable part for each author as specified in `readings.zh.md`. There were 184 blocks in the two days after the initial five. X1's two mean contrasts of adjacent with all step pairs were −0.11960 and −0.08023. Across 88 same-phase pairs X2's mean log contrast of original minus swapped pairs was −0.03751. Across 178 consecutive triples X3's mean oriented area was 0.003415, or 0.003209 with fixed-strength conversion. In D2 there were only 10 triples and each mean turned negative when its largest absolute term was omitted. On neither day did X4's excess overlap or pair-swap loss exceed the 5% and 3% thresholds respectively. X5's weighted fraction forecasts had errors of 0.09075 and 0.08618 against the two satellite medians' 0.10055 and 0.09664. Only one satellite retained a lead in D2. X6's mean rank of the sustained threshold was 4.13 against 6.78 under random order. The descriptions share data, most of which were revealed in later rounds. The authors' entire exploratory work was not audited.

**Checks and materials.** A separate reader and scoring path checked 936, 864 and 120 construction attempts and 288 version forecasts with no threshold disagreements. It still used the submitted instruments. In a separate directory following `guide.md`, 10 of 34 outputs were byte-identical and the other 24 matched numerically and structurally after removing timing fields.

The original 7 days are in `collective-answer-loss`. New observations came from the changing NOAA/NWS SWPC feeds for the [primary](https://services.swpc.noaa.gov/json/goes/primary/magnetometers-1-day.json) and [secondary](https://services.swpc.noaa.gov/json/goes/secondary/magnetometers-1-day.json) satellites. See the [component descriptions](https://www.spaceweather.gov/products/goes-magnetometer) and [NWS public-domain terms](https://www.weather.gov/disclaimer/). The follow-up inventory comes from [NOAA/NESDIS NCEI](https://www.ncei.noaa.gov/products/goes-r-magnetometer). Study code and records are released under CC BY 4.0. These unofficial results are unsuitable for operational use.

| Use | Files |
|---|---|
| Protocol, materials and reproduction guide | `guide.md`, `protocol.zh.md`, `materials.json`, `initial-lock.json`, `tool-lock.json`, `later-lock.json` |
| Participants’ notes, programs, reviewed digests, draw and exchanges | `programs.txt`, `assemble.py`, `notes.json`, `reviewed.json`, `exchanges.json`, `draw.json`, `prior.zh.md`, `unpack.py` |
| Early data recovery, measurement banks and expansion | `recover.py`, `base.py`, `expansion.py`, `known0.py`, `known1.py`, `banks.json` |
| Dispatch, feedback and time checks | `dispatch.py`, `host-audit.json` |
| Retrieval log, retained extracts and splice | `bridge-source-receipt.json`, `capture-bridge.json`, `primary-bridge.json`, `secondary-bridge.json`, `splice.py` |
| Overlap and numerical rank | `variety.py`, `variety-1.json`, `variety-2.json` |
| Evaluation, controls and independent scoring | `assay.py`, `controls.py`, `batch.py`, `comparison.py`, `audit_x.py`, `independent-D2.json`, `results-D2.json` |
| Constructions and forecasts across four versions | `D2-X1.json`, `D2-X2.json`, `D2-X3.json`, `D2-X4.json`, `D2-X5.json`, `D2-X6.json` |
| Earlier generic solver and old-gradient deletion | `tool.zh.md`, `tool.py`, `tool_check.py`, `baseline-D2.json`, `tool-D2-X1.json`, `tool-D2-X2.json`, `tool-D2-X3.json`, `tool-D2-X4.json`, `tool-D2-X5.json`, `tool-D2-X6.json` |
| First versions on later questions, cuts and checks | `later.zh.md`, `cuts.json`, `later.py`, `audit_later.py`, `later-D2.json`, `later-audit-D2.json`, `later-D2-X1.json`, `later-D2-X2.json`, `later-D2-X3.json`, `later-D2-X4.json`, `later-D2-X5.json`, `later-D2-X6.json` |
| Host change to the sixth solver after seeing transfer results | `direction-swap.zh.md`, `swap.py`, `swap-D2.json`, `swap-D2-X1.json`, `swap-D2-X2.json`, `swap-D2-X3.json`, `swap-D2-X4.json`, `swap-D2-X5.json` |
| Recalculated empirical expectations from the first round | `readings.zh.md`, `readings.py`, `readings-initial.json`, `readings-D2.json` |
| Separate plan for four earlier periods, source list and fixed coefficients | `seasons.zh.md`, `seasons-lock.json`, `schedule.json`, `frozen.json` |
| Follow-up teaching plan on time direction and length-matched materials | `arrow.zh.md`, `arrow-inputs.json`, `arrow-lock.json` |
| Supplementary transfer test preserving forecast loss and code digests | `mirror-lock.json`, `mirror.zh.md`, `post.zh.md`, `post-lock.json` |

## Uncertainties

The programs use numerical interfaces. A reusable solver may suffice. The possibility of new old-measurement constraints was announced, so participants could have deliberately provided for it. Self-chosen targets differ in difficulty, and cuts also remove fallback steps. Repeated tests on one target are dependent. Equal answers within tolerance establish neither physical feasibility nor historical novelty. The counterfactual for each participant, the origin of internal knowledge and other unsubmitted discoveries remain unknown.

## Open problems

**Prospective test still pending.** U2 spans 2026-12-29 22:00 to 2026-12-30 01:00 UTC, end excluded. We count only blocks beginning at least 5 minutes after public release. Each period needs at least 8 blocks. Rolling programs can use available past records. Later snapshots will be compared over the overlap and will not revise the earlier archive. A first program must reach 75% in both periods on the same set of at least 4 peers' targets. Also report which of these fall to at most 25% in both with the cut.

For teaching, average the two periods equally. Use version four minus version three per person and take the T mean minus the G mean. Require at least 20 percentage points of additional gain overall, positive in each period, a one-sided inclusive tail no larger than 1/20 over all 20 assignments, and at least 2 T authors rising from at most 25% to at least 75% in each period. Separately, on each author's fourth program, ask whether forecast error in both periods beats its rival and each of recent, last, historical median and phase median by at least 10%, with M1 success of at least 75% in each period. These criteria are conjunctive within each test.

**Separate questions for follow-up.** After reading the participants' work, I turned some previously unspecified operations into falsifiable tests. X3 studied finding a second solution with squared turning contrast and the endpoints fixed. Applied to other authors' version two forecasts, can equal loss hide opposite signs of error? `mirror.zh.md` was written after version three and allocation. `post.zh.md` follows a look at fourth drafts and a development trial. Both plans were recorded before D2 retrieval and run on D2 by submission. In the latter, X2 passed 0/72 with version three and 32/72 with version four, falling to 0/72 after deleting its new branch. The content of that branch motivated this check. The individual constructions and extended comparisons with the remaining authors will be reported separately. They do not replace the primary criterion. Also, none of the 20 old mathematical readings distinguish time reversal. Can anonymous new readings identify order on other dates and outperform endpoint differences? Can teaching the observed relationship improve fresh sessions' decisions after removing linear trends? The four external periods and lessons are fixed in the attachments. Results on the new tests are pending. Digests check identity and cannot establish when local decisions were made.
