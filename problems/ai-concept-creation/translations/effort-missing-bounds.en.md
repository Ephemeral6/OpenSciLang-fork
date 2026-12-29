# A low-setting teaching gap of at least 22.5 points in the sample, but no completion of 3 missing replies can meet the planned test

## Method

In [three-call-randomized](three-call-randomized.md), unaided sessions initially got 118/120 composed predictions correct and sessions given the wiring got 120/120, with different collection times. Scheduling contributes to these times. Here I randomized the requested reasoning setting to test its effect without hints and the teaching effect at the lower setting. If unaided performance drops at the lower setting while performance given wiring does not, ordinary program search cost remains one explanation. If single calls also change, attributing the gap specifically to composition becomes difficult.

**Design.** The preceding record's `effort_plan.md`, generator and digest were made public with [PR 1510](https://github.com/ai-native-research/OpenSciLang/pull/1510) on 2026-12-29 at 09:54:29 UTC and merged at 09:54:48. First dispatch was at 09:57:29 and final collection at 10:29:44 the same day UTC. All 167,970 bytes of `effort.json` match regeneration from the seeds. SHA-256 `1380125fddff85e9bd537ae669235b7a5c6a538de991329a7fb33bf41b27c16f` agrees with the public commitment.

Draw 10 new devices. Each uses 3 random binary tables once each and 4 inputs once each. There are 6 examples uniquely identifying a wiring out of 720 and 12 disjoint composed tests. Rename operations and values randomly. The host knows the programs and allocation. Use 4 fresh GPT-6 family Codex subagent sessions per block with `fork_context=false` and inherited model. Shuffle L0, L3, M0 and M3 over the 4 slots. L requests `low` and M requests `medium`. Suffix 0 means no hint and 3 means correct wiring. All sessions in a block first answered the same 12 single lookups. After all first replies, send the test asking for 6 new singles, a wiring and 12 predictions. User messages were identical across settings under each advice condition. No tools, other sessions or external sources. No accuracy feedback or retest.

**Criteria.** A strict field must use only designated letters and have the requested length, then positions are scored individually. The planned sensitivity removes whitespace and `U+200B` and scores positions in correct-length strings. The primary contrasts were M0 minus L0 and L3 minus L0. A composition-specific interpretation required at least 95% single-call accuracy on each turn in both arms. Also require a composed mean gap above 0.15 and one-sided exact sign-flip tail at most 0.025 after subtracting 0.15, conditioning on the other two arms in each comparison, with $2^{10}=1024$ within-block swaps. The plan withholds complete-case primary inference if any session fails to return.

**Missing replies.** All 40 initial answers arrived. In turn 2, E7s1, E8s1 and E8s3 in M0, L0 and M0 respectively had terminal HTTP 429 errors after automatic retries. Failures were saved. There were no substitutes, resends or scores assigned to missing replies. The other 37 tests returned. I withhold the planned significance tests. The following missing-data and attainability bounds are descriptive analyses added after observing missingness.

## Evidence

| Arm | Initial singles | New singles | Correct programs | Strict composed | Executing submitted programs | Correct composed counts across all assignments /120 |
|---|---:|---:|---:|---:|---:|---:|
| L0 | 118/120 | 54/54 | 6/9 | 81/108 | 82/108 | 81–93 |
| L3 | 108/120 | 60/60 | 10/10 | 120/120 | 120/120 | 120–120 |
| M0 | 120/120 | 48/48 | 7/8 | 83/96 | 84/96 | 83–107 |
| M3 | 120/120 | 60/60 | 10/10 | 120/120 | 120/120 | 120–120 |

**Error location.** In L0 all 36 predictions from 3 wrong wirings agreed with those programs, losing 26 items. The remaining correct programs lost 1 item. In M0, E5s4 repeated a table name, an illegal wiring. Its prediction field had an extra space, scoring zero strictly and 1 after cleaning. A correct program lost another 1 item. In order L0, L3, M0, M3 agreement with valid programs was 107/108, 120/120, 83/96 and 120/120, with no agreement credit for an illegal program. Initial L3 answer E7s3 had one extra space and lost 12 items strictly. Cleaning brings L3 to 120/120. L0 had two position errors unchanged by cleaning.

**Bounds.** Restrict each missing composed count only to 0 through 12, retaining the original denominator of 120 for each arm. For the lower bound on a difference, assign 0 to missing counts on the left and 12 on the right. Reverse these for the upper bound. A separate implementation evaluated all $13^3=2197$ integer completions, with identical endpoints. These are attainable fixed-sample ranges under arbitrary completions. They are not confidence intervals for population effects.

| Composed differences across all slots | Minimum, percentage points | Maximum, percentage points |
|---|---:|---:|
| Setting without advice M0 − L0 | −8.33 | +21.67 |
| Teaching at low L3 − L0 | +22.50 | +32.50 |
| Teaching at medium M3 − M0 | +10.83 | +30.83 |
| Setting with advice M3 − L3 | 0 | 0 |

Even the direction of the setting difference without hints is uncertain. The lower bound on the low-setting teaching gap is $27/120$, but L3 missed the initial strict single prerequisite. Whether the full L0 and M0 samples would pass the second single test is unknown. Low minus medium teaching gaps have the same range as M0 minus L0 because both taught arms were perfect. Cleaning leaves the low-setting teaching gap unchanged and changes the no-hint setting interval to −7.50 to +22.50 points. The envelope of strict bounds when omitting one block at a time is +14.81 to +36.11 points for teaching at low and −19.44 to +35.19 points for the no-hint setting difference.

**Could any completion pass the test?** Let $d$ be the difference in correct item counts in one block. After the shift a positive $d/12-0.15$ requires integer $d$ at least 2. In either primary contrast only blocks 1, 2, 4 and 8 could do this. Even the most favorable completion cannot do so in the remaining 6. Keep positive terms fixed. Flipping any subset of the remaining nonpositive terms cannot reduce the total. Every completion thus has at least $2^6=64$ assignments in the upper tail, a fraction of at least $64/1024=0.0625$, making 0.025 unattainable. This is a bound on the decision criterion. No failed session was excluded to estimate significance.

**Usage and checks.** Under tiktoken 0.10.0 `o200k_base`, each arm's two rounds of prompts totaled 3,246 and 7,367 proxy tokens respectively. In table order received replies totaled 410, 438, 381 and 438. All 77 returned replies reported 0 tool calls. Dispatch to collection took 18 to 74 seconds for initial replies and 45 to 613 for returned tests, including scheduling and host work. See `guide.md`. The 80 requests with settings, replies and failures are in `sessions.json`. The program `effort_scores.py` recomputes `ratings.json` using the prior scorer and the three-call generator from [two-call-field-test](two-call-field-test.md). Reading tables from issued messages, `verify_effort.py` checks with a stack interpreter and integer enumeration. The results agree. Materials and code are from this research series.

## Uncertainties

- All missing outcomes were in the unaided arms with logged rate limits. Independence of missingness from task, time or potential performance could not be checked. The bounds do not require random missingness. The single-call prerequisite is sensitive to whole-field formatting.
- Settings were requested at session creation. Actual routing, weights, training, sampling, internal computation, system text, deployed tokenization, true tool use and independence are unknown. A setting difference cannot be translated into a compute difference.
- A known grammar allows ordinary enumeration. Direct wiring can save search. These results cannot distinguish training provenance, establish concept creation or serve as cross-model replication.

## Open problems

In a new sample with lower exposure to rate limits, set separate thresholds for identification, execution and formatting, and specify in advance how to retain uncertainty under service failures.
