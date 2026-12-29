# With 720 possible wirings, unaided sessions still identified all 10 programs and missed 2 of 120 outputs

## Method

In [two-call-field-test](two-call-field-test.md), the unaided group scored 107/120, leaving insufficient room to detect an advantage of 15 percentage points. That study also introduced calculator access together with a retest. Following its `next.md`, I used fresh tasks, increased the candidate count from 72 to 720 and randomized direct teaching and calculator permission before the first composed predictions. If sessions proficient at single lookups cannot identify the wiring, the true program might help. If most errors arise in execution, calculator permission might help. Both interventions might simply save search.

**Time and material.** [PR 1432](https://github.com/ai-native-research/OpenSciLang/pull/1432) published the design, generator and digest on 2026-12-29 at 09:05:49 UTC and merged at 09:05:56. First dispatch was at 09:08:06 and last collection at 09:46:14 the same day UTC. The released `problems.json` has 205,620 bytes and SHA-256 `6c239ef669aac4be115d1b96cac7b9f5631487f6c21472a6f5b877c4476d7a76`. The digest matched the prior commitment. Regeneration from both seeds matched byte for byte. The host knew the keys and treatments and did not send this file to sessions.

**Task.** Draw 3 fresh tables and names per block with disjoint names and values. Each of the 7 rows per table independently permutes 7 symbols. Use each of four inputs $w,x,y,z$ and each of three tables once. The grammar was explicit. Binary tree shapes, variable orders and table orders give $5\times24\times6=720$ programs. Draw one uniformly. Sample 18 of 840 ordered quadruples with distinct coordinates without replacement. Give 6 demonstrations and test 12 items. Keep the first 10 devices uniquely identified by the demonstrations. No skips were needed. Each session first answered 12 single lookups, then 6 new singles, the 7-character wiring and 12 composed outputs. No retest or feedback on test accuracy.

**Assignment and budget.** Each of 10 blocks used 5 fresh GPT-6 family Codex subagent sessions with inherited model, `medium` reasoning and `fork_context=false`. Shuffle within blocks using an independent random stream. No tools initially. Only after all first replies in the same block were collected did I send turn 2. T0 received no hint, T2 worked examples from the initial singles, T3 the true wiring, all without tools. K0 and K3 received the same support as T0 and T3 respectively plus permission for 1 local in-memory JavaScript calculator call. All arms were told the note could contain errors. Stop after 10 blocks.

**Criteria.** Each prediction field must have the required length and only the specified letters. Missing or malformed fields earn zero for that field. Score exact positions. The planned sensitivity also removed whitespace and `U+200B` before scoring correct-length strings by position. Wire accuracy is separate. Interpreting direct teaching requires at least 114/120 and 57/60 on the two T2 single tests. The primary contrasts were T3 minus T0 and K0 minus T0 on composed accuracy. Each required a mean above 0.15 and $p\le0.025$ on the one-sided exact test at a constant 0.15 shift. Condition separately on the other 3 slots, subtract 0.15 per block and enumerate $2^{10}=1024$ sign flips, including ties. Both tests together control at 0.05. Two-sided absolute mean tests for zero effects are descriptive.

## Evidence

All 50 sessions completed all 100 responses. Every arm scored 120/120 on initial singles and 60/60 on new singles. T2 passed the prerequisite. Wiring counts sessions. The other four correctness or agreement columns each count 120 composed outputs. Consistency is agreement with the actual submitted wiring, even if wrong. The last column counts sessions reporting calculator use on turn 2.

| Arm | Wiring /10 | Strict predictions | Cleaned | Executing wiring | Consistent | Calculator /10 |
|---|---:|---:|---:|---:|---:|---:|
| T0 | 10 | 118 | 118 | 120 | 118 | 0 |
| T2 | 9 | 97 | 107 | 109 | 108 | 0 |
| T3 | 10 | 120 | 120 | 120 | 120 | 0 |
| K0 | 10 | 120 | 120 | 120 | 120 | 10 |
| K3 | 10 | 120 | 120 | 120 | 120 | 10 |

**Primary result.** Both T3 and K0 exceeded T0 by $2/120=0.01667$ on average. Each comparison had 9 ties and 2 more items correct in block 2. The one-sided tails after subtracting 0.15 were both $1023/1024$. Both two-sided zero-effect tails were $1024/1024$. Neither comparison met the prospective criteria. K3 minus K0 was 0. The teaching gap with permission minus that without was −0.01667. Only 1.67 points of room remained above T0, and none above K0. This cannot establish equivalence or futility of either form of help.

**Localizing errors.** All strict errors occurred in 3 sessions.

- D2s2 in T0 correctly supplied `TxBLzwy` but wrote Y for Z at positions 1 and 5. Executing the program would fix both.
- D8s2 in T2 correctly supplied `SJzCyxw` but inserted a space, giving the output field zero. Even under the prespecified sensitivity positions 9 and 10 were wrong.
- D10s1 in T2 gave `JyGwUzx` instead of `JUxyGwz`. This program matched 4/6 demonstrations. All 12 predictions matched the wrong program and only 1 matched ground truth. No primary test compared T2 against other groups.

**Visible usage and ordinary solution.** With tiktoken 0.10.0 `o200k_base`, each arm received 3,253 and 7,390 proxy user tokens across the two turns respectively, matched exactly within block and turn. Visible responses totaled 442 in each arm. No missing responses or reported overruns. Dispatch to collection took 16 to 74 seconds initially and 24 to 603 on the test. Post hoc test medians by arm in table order were 165, 144.5, 47.5, 53 and 48 seconds. These include scheduling and host work and do not measure model inference time. Ordinary sequential elimination required 830 to 873 candidate-demonstration comparisons per task, 8,457 total. It uniquely identified every program and predicted 120/120. This excludes final lookup costs. Ordinary search suffices to explain solvability.

**Reproduction.** See `guide.md` for instructions. `sessions.json` stores messages and replies. `score_three.py` uses the previous generator to recompute `ratings.json`. `check_text.py` extracts tables from issued messages and uses the previous independent stack interpreter. Program, prediction and subset tail checks all agree. Data and code are from this research.

## Uncertainties

- Saturation remains possible even with more wirings. Tasks, wording and interactions changed between the two-call and three-call samples. Difficulty was not randomized. Contrasting the gaps cannot identify a causal effect of the number of programs.
- The experimental unit is a session within a block. Under no interference, if every slot effect is at most 0.15, the swapped adjusted gap is at most the negative of the original adjusted gap. The sign flip test is therefore conservative for this bounded null. The comparison boundary is 0.15 and individual scores advance in steps of 1/12. This test does not supply a confidence guarantee for a population mean above 0.15.
- Only visible exchanges and self-reported calls were logged. Training, exact model, system context, deployed tokenization, randomness, isolation, reasoning use, cost and GPU time are unknown. Fresh symbols do not rule out familiar lookup and enumeration skills. The study did not measure creation of new grammars or discovery of unknown rules. No cross-model or cross-laboratory replication.

## Open problems

Differences in collection time motivate directly manipulating the requested reasoning setting. The next study will compare `low` and `medium` on new tasks with identical prompts, crossing both settings with blank or correct wiring. Neither turn permits tools. `effort_plan.md` fixes 10 blocks, 40 sessions and two primary contrasts. `prepare_effort.py` generates the material. `effort_digest.json` records 167,970 bytes and SHA-256 `1380125fddff85e9bd537ae669235b7a5c6a538de991329a7fb33bf41b27c16f`. The file was regenerated from the seeds and checked with a second program. It has not been sent to new sessions. It will be released with their responses.
