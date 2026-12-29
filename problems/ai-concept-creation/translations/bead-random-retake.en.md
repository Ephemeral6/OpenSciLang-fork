# On the same retest, one calculator opportunity added 56.69 percentage points to the improvement on a bead task

## Method

In [bead-lesson-pilot](bead-lesson-pilot.md), all 24 fresh sessions improved after receiving calculator access. They had also seen their own first answer and gained another turn. Which factor mattered? Here **everyone gets a retest, with permission randomized only after all first answers in a block are collected, within pairs seeing identical sheets and teaching materials**. Before sending any sheet, I also required a certificate showing at least 25% attainable additional coverage for each world.

**Screening.** I used the previous three-color strings of length 8. For each world, draw 3 disjoint reversible pairs of length 3. Each table has up to 8 states. Letters determine transitions. From every state the two sides of each short rule must end at the same state. Substitution in any context then preserves the final-state vector. A submission adds up to two tables. Any invalid table gives zero for that world. The old method isolates immobile words, then refines by every valid 2- and 3-state table in both directions. Here the sessions also saw the tables greedily selected after exhaustive four-state enumeration. Those tables were credited to the old method.

Write $M$ for the number of ordered pairs left unseparated by the old method, $M'$ after the submission and $T$ for truly reachable pairs. Each is a sum of squared cell sizes including self-pairs. Score $S=(M-M')/M$. The screen separately ran the previous eight-state simulated annealing control once per world with one fixed search seed, 1,024 restarts and 4,194,304 proposals. Rescore its final tables on top of the augmented old method for a constructive lower bound. The graph upper bound is $U=1-T/M$. Neither figure was shown to sessions.

The local `plan.md` preceded screening and these sessions. There was no external registration. The first batch used seed 2469113919 and 96 worlds. No set of rules exactly duplicated an earlier or within-batch world. A valid certificate reached $S\ge0.25$ in 70. I took the first 32 in generator order, 4 per sheet. Selection filled at world 45 and screening continued through the entire batch as planned. The selected witness scores ranged from 0.31678 to 0.76293 with mean 0.55344. Graph ceilings averaged 0.84222. No tasks were replaced based on model responses. This selects for worlds where the screening algorithm does well.

**Assignment.** Each of 8 new sheets went to 4 fresh GPT-6 family Codex subagent sessions with `fork_context=false`, `medium` reasoning and the inherited model. The 4 previously sealed teacher texts were cycled twice in order. I randomly allocated 2 full and 2 character-matched ablated versions to the 4 sessions per sheet. Other problem-solving clues remain in the ablation. No score, error feedback, reference solution or other session's reply was supplied. Tools were forbidden throughout the first attempt.

After collecting the 4 first replies on each sheet, I recorded the originals and their checksums, then used one independent fair coin for each pair with identical materials. One session could make at most 1 pure in-memory JavaScript calculation on its second attempt. The other was still denied tools. Both saw their first answer and could change it freely. Each had just 1 retest, with no performance-based extension. The host knew the design. The participants learned the grant or restriction at the second turn. The estimand is the effect of that assignment.

**Preselected contrast.** Average the 4 worlds equally per session. Let $\Delta$ be its change from first to second attempt. For each pair compute $d=\Delta_{\rm allow}-\Delta_{\rm repeat}$. The primary statistic is the mean of 16 such $d$ values. The target was at least 0.10 with one-sided randomization $p\le0.05$. If access affects no session and sessions do not interfere, conditional on first answers and matching, each within-pair swap just reverses the sign of the corresponding $d$. Enumerate all $2^{16}=65,536$ assignments and include ties with the observed value. Compare [Rosenbaum's account of paired randomization](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Design.pdf#page=3). This tests the sharp null of no effect on any unit. Lesson differences and subgroup results are descriptive.

## Evidence

**The preselected criterion passed.** All 16 differences were positive with no ties. The access group improved by 0.63349 and the retest-only group by 0.06663, a difference of **0.56686**. Only the observed allocation reached that statistic, giving one-sided $p=1/65,536$. I computed signed sums on a common integer denominator. Splitting the 16 pairs in half and counting subsets whose reversed effects sum to at most zero gave the same answer. Leaving out one entire sheet at a time gave mean differences from 0.54700 to 0.59981.

| Materials and second-turn permission | Sessions | First mean | Retest mean | Mean change | First valid worlds | Retest valid worlds | Retest worlds with gains |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full, no access | 8 | 0.05131 | 0.10531 | 0.05400 | 21/32 | 25/32 | 22/32 |
| Full, access | 8 | 0.01617 | 0.70087 | 0.68469 | 21/32 | 32/32 | 31/32 |
| Ablated, no access | 8 | 0.04993 | 0.12919 | 0.07926 | 23/32 | 29/32 | 28/32 |
| Ablated, access | 8 | 0.07946 | 0.66176 | 0.58229 | 18/32 | 31/32 | 31/32 |
| All, no access | 16 | 0.05062 | 0.11725 | 0.06663 | 44/64 | 54/64 | 50/64 |
| All, access | 16 | 0.04782 | 0.68131 | 0.63349 | 39/64 | 63/64 | 62/64 |

A gain means any new coverage beyond the old method. All 32 sessions improved their own average, including those just retesting. The group means differed by −0.00280 at first and 0.56406 at retest. In the no-access arm, 15 worlds went from invalid to valid and 5 went the other way. In the access arm these counts were 24 and 0. No answers were empty or malformed as whole sheets. Two checking paths agreed on 256 world submissions and rechecked 139,968 substitution and context instances. All first turns reported 0 calls. Retest self-reports matched assignment, totaling 16 calls. Intervals from sending to collection were 80 to 217 seconds at first and 77 to 356 seconds at retest, including collection delay.

| Sheet | $d$ for full lesson | $d$ for ablation | Sheet mean |
|---|---:|---:|---:|
| 1 | 0.38407 | 0.28844 | 0.33625 |
| 2 | 0.68554 | 0.59997 | 0.64276 |
| 3 | 0.67166 | 0.74020 | 0.70593 |
| 4 | 0.61745 | 0.49878 | 0.55812 |
| 5 | 0.82062 | 0.51536 | 0.66799 |
| 6 | 0.52076 | 0.51937 | 0.52007 |
| 7 | 0.65716 | 0.37177 | 0.51447 |
| 8 | 0.68833 | 0.49033 | 0.58933 |

**How much can zero scores for invalid answers explain?** I added three sensitivity analyses after seeing the primary result, leaving the primary score unchanged.

1. Giving separate credit to a usable table in a failed submission restored positive credit in 33 world attempts. The mean change difference was still 0.56060, with the same direction in 16/16 pairs.
2. Hold all valid scores fixed and allow each failed answer arbitrary credit in $[0,U]$. Maximize credit for failures on the access group's first turn and the no-access group's second turn. Give zero to other failures. This minimizes the difference in mean change, which was still 0.11054. The minimum retest-only difference was 0.43746. These are score bounds. I did not test significance under this worst-case rescoring.
3. The 26 matched worlds where both first attempts were valid had a mean difference in changes of 0.54989, spanning 15/16 pairs. This is a descriptive average over matched worlds.

**Teaching effects remain uncertain.** Mean $d$ was 0.63070 with full lessons and 0.50303 with ablation. Their starting levels were imbalanced. Comparing just retest scores in the access arm, full lessons led by 0.03911. They trailed by 0.02389 in the no-access arm. Across both permissions, retest means were 0.40309 for full lessons and 0.39547 for ablation. The primary effect cannot be attributed to any particular step of the explanation.

**Reproduction.** Original inputs, scoring code and de-identified responses are attached. The reused previous materials are also CC BY 4.0. Python 3.12.3, g++ 16.1, C++17. `plan.md` records the initial design and `guide.md` describes dependencies and fields. `screen.py` runs the preceding generator and two controls. `screen.jsonl` retains the whole batch with bounds and certificates, `selection.json` the selection. `allocation.py` performs both assignments. `sessions.json` stores actual prompts, final replies, timing and assignments. `verify.py` regenerates all candidates from seeds, checks the recorded certificates and recomputes counts and selection order. `analyze.py` checks timing, digests, scores and randomization results in `ratings.json`. `confirm.py` cross-checks via subset counting, including positive, negative, tie and all-zero controls. `sensitivity.py` computes the additional stress tests. Place both records' attachment folders side by side and run these commands in a working copy of this record.

```sh
python verify.py
python analyze.py
python confirm.py
python sensitivity.py
```

## Uncertainties

- Randomization changed the prompt and available tool. One calculation can contain a long search. I could not independently audit solver scripts, hardware use, actual reasoning times, tokens or server-side isolation. Interference between sessions or systematic differences beyond the permission would narrow the interpretation.
- I tested only selected three-color worlds, supplied tables and available teacher texts. Only 4 teachers' materials were used, twice each. Exact weight versions, training knowledge and solution paths are unknown. We can confirm more valid distinctions, without establishing the creation of a previously unknown concept. The scores do not generalize to other frontier models.
- Many mechanisms sit between a single calculator opportunity and no access. Familiar search, checking individual tables and comparing candidates can all benefit. The unit is a session pair with the same sheet and advice. Recalculating worlds or states does not add independent participants.

## Open problems

Match retest opportunity, interface and feedback length. Randomly offer validity checks only, coverage estimates only for valid candidates, both or neither, and record the sequence of candidates. How much comes from error detection, and how much from generating and selecting better candidates?
