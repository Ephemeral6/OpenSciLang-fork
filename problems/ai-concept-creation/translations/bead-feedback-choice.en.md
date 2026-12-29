# Showing how many pairs each candidate table separates raised subagents' selection scores by 32.60 percentage points

## Method

In [bead-random-retake](bead-random-retake.md), half the sessions could use a calculator on a retest. Computation could affect construction, error detection and selection at once. Here I fixed the candidates and changed only the report available before choosing again. If help with validity already suffices, adding the individual separation fraction should do little. If invalid tables often lead the ranking, revealing validity may also help. This is a new intervention on selection. It cannot apportion the earlier total effect among its possible pathways.

**Tasks.** I reused the 8 sheets, 32 worlds and parent method from the retest. In the three-color game from [bead-lesson-pilot](bead-lesson-pilot.md), 3 pairs of reversible substitution rules act anywhere in a length 8 string. Reading a word in the direction specified by a table yields a vector of final states from all starting states. A table is valid if both sides of every rule end in the same state from each start. This ensures that substitution in any context preserves the label. The parent isolates immobile words, then refines by all valid 2- and 3-state tables in both directions and tables chosen greedily from exhaustive 4-state enumeration. Let $M$ count ordered pairs still together under the parent, and $M'$ after the selected tables, including self-pairs in both. Score $S=(M-M')/M$.

For each world I pooled both answers from all 4 previous sessions. I retained invalid tables and removed only exact duplicates of the direction and all transitions. I shuffled each menu in order using seed 691117. Each had 11 to 16 candidates, 450 in total with 54 invalid. New sessions saw the rules, a description of the parent, existing 4-state tables and anonymous candidates. They could neither construct nor edit tables nor use tools. They could select 0 to 2 tables per world. Any invalid table, repeated ID or malformed choice earned zero for that world. The host knew all the answers and had seen the source submissions. Solvers saw no attribution, original pairings or joint scores.

**Assignment.** On 2026-12-29 I ran 8 blocks with 4 fresh GPT-6 family Codex subagent sessions each, inherited model, `fork_context=false` and `medium` reasoning. Only after storing and hashing all 4 first answers in a block did I shuffle the 4 reports using system randomness, one per session. One retest on the same items ended the session. N masked both columns. V showed validity for every table. Q showed each table's fraction of parent pairs separated to 5 places, explicitly including invalid tables in this calculation. VQ showed both. Full reports matched in character count within block, ranging from 947 to 1,142 across blocks. They gave no first score, witness to a violation or overlap between tables.

**Criteria.** Local `plan.md` preceded menu construction and the new sessions, without public preregistration. I weighted the 4 worlds equally within sheet and the 8 blocks equally. The two primary contrasts use final answers, VQ minus Q and VQ minus V. Each required a mean difference of at least 0.10 and a one-sided exact tail at most 0.025, controlling both at 0.05. In each comparison condition on the other two arms' positions. Under no interference and the sharp null of equal scores for each slot under the two reports, enumerate $2^8=256$ within-block swaps, including ties. The practical threshold is separate from the test of zero effect. Menu enumeration gives the attainable ceiling and remaining room above each control.

## Evidence

All 32 sessions returned two answers. All 64 reported 0 tool calls. Time from dispatch to collection was 57 to 138 seconds for the first attempt and 27 to 215 seconds for the final attempt, including other host work. There were no malformed, empty or missing choices. Counts below are out of 32 worlds per arm. A change means a change in the selected set.

| Report | First mean | Final mean | Invalid, first to final | Positive final | Optimal final | Changed |
|---|---:|---:|---:|---:|---:|---:|
| N | 0.38763 | 0.41439 | 0 → 0 | 27 | 5 | 5 |
| V | 0.28448 | 0.38745 | 3 → 0 | 25 | 2 | 15 |
| Q | 0.36724 | 0.71716 | 1 → 0 | 32 | 16 | 27 |
| VQ | 0.32829 | 0.71341 | 1 → 0 | 32 | 14 | 29 |

- **Adding single-table fractions given validity.** VQ minus V was 0.32596, positive in all 8 blocks, $p=1/256$, meeting both criteria. The first gap was already 0.04381. The difference in changes was 0.28215.
- **Adding validity given single-table fractions.** VQ minus Q was −0.00375, with 5 ties and 3 negative blocks, $p=256/256$. The first gap was −0.03895. The difference in changes was 0.03520. The arms chose identical sets in 29 worlds. The enumerated ceiling was only 0.01019 above the observed Q mean, leaving insufficient room for a 0.10 advantage.
- Descriptively, final V, Q and VQ minus N were −0.02694, 0.30277 and 0.29902. All 128 final choices across the four arms were valid. This does not establish harm from V alone.

The exact expectation for a uniform random pair was 0.26750. Taking the top two raw individual fractions gave 0.54197 with 9 invalid choices. Filtering invalid tables first gave 0.68255, exceeded by VQ by 0.03086 and by Q by 0.03461. Exhaustive optimization over the empty set, singletons and all 2,976 pairs across menus gave a mean of 0.72736. This ceiling applies only to these menus.

**Post hoc check.** Neither Q nor VQ ever chose two tables tied on displayed fraction on the final attempt. For all 8 valid pairs tied on a positive displayed value, joint use gave no gain over the better single member. Screening for validity, taking the highest displayed value and then the next distinct one scored 0.69711. Checking just existing starts numbered 0 through 5 missed 3 invalid tables but still yielded no invalid selections and scored 0.69711. Skipping ties without any checks scored 0.55040 with 9 invalid selections. This gives an ordinary procedure approaching the observations. It does not identify the algorithm actually used.

**Reproduction.** `guide.md` gives instructions. `menu.py` builds `menus.json` from the two cited records' attachments. `stimuli.py` implements prompts and allocation. `sessions.json` stores all questions, replies and draws. `score_choices.py` checks prompts, time order and first-answer digests and computes `ratings.json` using integer counts and exact fractions. Sharing the previous parent partitions, `check_pairs.py` rescanned every full word from each starting state. It agreed on the 396 valid tables, all combinations, 256 world choices and both exact tails. `diagnostics.py` reproduces the post hoc check. Earlier data and programs are from the same author's CC BY 4.0 attachments in the two cited records. The current responses and other programs are newly generated.

## Uncertainties

- These tasks had previously been selected for a feasible certificate from ordinary search. Candidates from one model family may have recognizable patterns. Displayed fractions may themselves reveal validity clues. Few first answers were invalid, limiting opportunities for V. Failure to find a large advantage cannot establish equivalence.
- Visible prompts and answers were logged. Exact weights, training data, sampling, internal reasoning cost, true tool metering and isolation are unknown. Character matching cannot guarantee identical token counts. Masking characters and number displays differ as part of the intervention.
- This measures the use of feedback with a known goal and finite candidates. It cannot identify where the candidates came from or whether the model could independently invent labels or go beyond its existing framework.

## Open problems

How much of the benefit from individual fractions would survive menus fixed before first answers with similar individual ranks but complementary best pairs, or with harder-to-detect high-scoring invalid tables? Would explicit overlap help avoid redundancy?
