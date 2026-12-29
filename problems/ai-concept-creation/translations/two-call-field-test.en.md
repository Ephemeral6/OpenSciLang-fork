# A single session accounted for 12 of the 13 extra correct predictions with direct wiring advice on a two-call test

## Method

This is a partial test of direction B in [frontier-llm-blind-replication](frontier-llm-blind-replication.md). After checking individual lookups, can providing the wiring improve accuracy on the first composed predictions by more than 15 percentage points over autonomous inference? Errors despite correct wiring would raise execution concerns. If sessions can infer the wiring unaided, check the remaining room for improvement. When ordinary enumeration can explain performance, high scores cannot be attributed to framework invention.

**Commitment.** The plan, generator and digest in [two-call-calibration](two-call-calibration.md) became public with [PR 1364](https://github.com/ai-native-research/OpenSciLang/pull/1364) on 2026-12-29 at 08:13:32 UTC and merged at 08:25:44. The first dispatch was at 08:28:22 and final collection at 08:51:51 the same day UTC. Attached `sealed.json` has 195,585 bytes and SHA-256 `986a0dea2c9e07b2d354a52d133a9331d5a307363c4b8e061682ef64a9a955ee`, matching the commitment. Rebuilding with its two seeds reproduced the exact bytes. The host knew the answers and allocation and did not show the file to participants. This binds the committed content without demonstrating absolute isolation.

**Task.** Each block used 3 fresh tables with 7 rows each. Each row was an independent permutation of 7 symbols. Table names and values were randomly renamed. Use 3 inputs once each and call 2 different tables once each. The inner output can be the row or column of the outer call. The combination grammar was explicit. Choose the truth uniformly from 72 wirings, show 6 examples and hold out 12 items. Keep the first 10 uniquely identified devices from the new stream, skipping 1 ambiguous one. Turn 1 asked for 12 single lookups. Turn 2 asked for 6 new singles, the wiring and predictions on 12 unseen inputs. No tools on either turn. Turn 3 repeated turn 2 without test answer feedback, with up to 1 local JavaScript in-memory calculator invocation permitted for everyone.

**Assignment.** Each block had 5 fresh GPT-6 family Codex subagent sessions, inherited model, `medium` reasoning and `fork_context=false`. The sealed independent permutations assigned each condition once per block. T0 had no hint, T1 generic advice, T2 worked singles from the first turn, T3 true wiring, F false wiring. The false hint was chosen uniformly from wrong programs with the most demonstration matches. Everyone was told that notes might be wrong. No other feedback. Stop after 10 blocks. All visible questions and final replies were stored. Internal reasoning was not collected.

**Scoring and criteria.** Score positions exactly. A blank, malformed or wrong-length field or one containing letters outside the required alphabet earned zero for that field. Score singles, wiring and predictions separately. Also execute the submitted wiring and compare it with the predictions. Both T2 single accuracies must first reach 95%. The sole primary contrast was T3 minus T0 on 12 composed predictions without tools, with equal block weights. Require a mean difference above 0.15 and a one-sided exact tail no greater than 0.05 after subtracting 0.15. Condition on the other 3 arms' slots and enumerate $2^{10}=1024$ within-block swaps including ties. Also report the two-sided absolute mean difference test for zero effects.

## Evidence

All 50 sessions completed 3 turns. The first two single columns correspond to the first two turns. Wiring and composed counts refer to turn 2, retest to turn 3. On retest all 5 arms got 60/60 singles and 10/10 wirings correct.

| Arm | Initial singles /120 | New singles /60 | Wiring /10 | Composed /120 | Retest composed /120 | Reported calculator use /10 |
|---|---:|---:|---:|---:|---:|---:|
| T0 | 96 | 60 | 9 | 107 | 119 | 2 |
| T1 | 120 | 60 | 10 | 120 | 120 | 0 |
| T2 | 120 | 60 | 10 | 120 | 120 | 1 |
| T3 | 120 | 60 | 10 | 120 | 120 | 3 |
| F | 108 | 60 | 10 | 120 | 120 | 0 |

**Primary result.** T2 passed the prerequisite. T3 minus T0 was $13/120=0.10833$, below the prospective gap. The one-sided tail after subtracting 0.15 was $586/1024$, the two-sided zero-effect tail $512/1024$. The two arms tied in 8 blocks. In the other 2 the differences were 12 items and 1 item. Exploratory leave-one-block-out gaps ranged from 0.00926 to 0.12037. With 107 items already correct in T0, even perfect T3 scores could add at most 10.83 points. Assignment was to sessions within blocks. The 120 symbols are not 120 independent trials.

**Identification or execution.** In block 3, T0 submitted `ZCzyx` instead of `ZCyzx`, reversing the inner arguments. The wrong program disagreed with all 6 examples. All 12 predictions matched that program and all were wrong. The session reported 1 calculator invocation on retest and corrected both the program and all predictions. In block 6, T0 gave the correct wiring twice and wrote L for H on the first item both times. Executing the submitted programs initially gives T0 108/120 correct, with 119/120 predictions consistent with those programs. On retest these counts were 120/120 and 119/120. Other arms had 120/120 on both measures on both turns. The gap shrank to $1/120=0.00833$ on retest. Time, a second attempt and calculator access changed together, preventing attribution.

**False hints and ordinary search.** Planted programs in F matched 2 to 4 demonstrations each and would have achieved only 17/120 if followed. On both turns F returned 10 correct programs, with 0 planted, other or invalid programs in each category. Only the submitted content is observable. I did not observe internal error correction. Ordinary sequential elimination took 85 to 99 candidate-demonstration comparisons per block, 904 in total, to recover every program and predict 120/120. This excludes the lookup cost of test predictions.

**Format and budget.** Initial single answers contained one extra space in W8s2, two zero-width spaces in W8s3 and Greek capital `U+039A` in W9s4. Post hoc, removing only whitespace and `U+200B` changes T0 from 96 to 108 and F from 108 to 120. Scoring correct-length strings after this cleaning by position without mapping lookalikes gives T0 119. Neither the T2 prerequisite nor the composed scores change. No format corrections entered primary scoring.

Using tiktoken 0.10.0 `o200k_base`, each arm received 3,272, 6,668 and 1,090 proxy tokens of user text respectively across the 3 turns, matched exactly within block and turn. Visible T0 replies totaled 706, and other arms 708 each. Dispatch to collection took 14 to 58, 34 to 162 and 13 to 49 seconds by turn, including other host work. All reported zero calls on the first two turns. On the last turn 6 sessions reported 1 and the rest zero. No missing replies or reported overruns.

**Reproduction and next commitment.** See `guide.md`. The 150 exchanges are in `sessions.json`. Using the previous generator, `score_trial.py` recomputes `ratings.json`. Reading the actual messages, `recheck.py` interprets programs with a stack and checks exact tails by subsets. Both agree. `count_text.py` checks visible token counts. The data and programs are from this research.

Given limited room in this trial, the next independent draw keeps 3 tables but uses 4 inputs and 3 calls, yielding $5\times24\times6=720$ wirings. Of 4,096 development tasks in `three.py`, 4,016 were uniquely identified by 6 examples. `development.json` gives the counts at every step. `validate_three.py` independently enumerates and verifies them. Under `next.md`, 10 new blocks will randomize calculator permission before the first composed prediction, comparing direct advice and permission separately against autonomous inference. The file with new unissued problems, answers and assignments has 205,620 bytes and SHA-256 `6c239ef669aac4be115d1b96cac7b9f5631487f6c21472a6f5b877c4476d7a76` as recorded in `next.json`. It has been regenerated and checked independently. The plaintext will be released only after subsequent replies are collected.

## Uncertainties

- The 0.15 constant additive boundary is a hypothetical comparison. Session scores advance in steps of 1/12. Without interference, when each slot effect is at most the boundary, the swapped adjusted gap cannot exceed the negative of the original adjusted gap. Sign flipping thus gives a conservative upper-tail test. It cannot supply a lower confidence bound above 0.15 on the population mean. Missing the threshold does not prove absence of a teaching effect.
- The tables and names were fresh. Familiar search and lookup skills within the known grammar can still explain performance. Training history, weight version, system context, sampling, deployed tokenization, actual computation and tool metering could not be verified. Counterexamples to the planted hints were readily available. Knowledge provenance was not identified.
- Only 1 model family and 10 screened tasks were measured. No cross-laboratory or cross-model replication or sequential evidence test was conducted. This cannot establish a general frontier-model limit on discovery.

## Open problems

With more possible programs, will sessions proficient at single calls more often misidentify programs or misexecute them? Will calculator access at first prediction change the teaching gap?
