# Matched study on short coloured strings

Local design fixed before recruiting any solver. This is a pilot, not a registered
trial or a test of historical originality. The host knows the task, rubric and random
world generator, with no target solution fixed. The experiment uses new model
sessions as participants. Prior runs with 80341/80342 are generator checks only.

## Intervention, timing and units

1. Four independently prompted GPT-6 family Codex subagents, no parent chat fork,
   no model override, medium reasoning setting. Each gets a different four-world
   sheet with n=8, block length 3, three disjoint reversible pairs, seeds 81301..81304.
   They see the rules and grading procedure. No method, parent solutions, prompts
   from other sessions, host files or network. First get a direct answer with no
   calculator, then allow at most six local JavaScript cells (no nested tools) with
   the same prompt history. No feedback after either answer. Lock each response
   before the next turn. Only then elicit one transferable lesson of at most 600
   Chinese characters without specific worlds or answers.
2. After lessons are frozen, prepare a removal variant (replace one operational
   step by neutral prose), a generic advice variant and a misleading variant
   (one explicitly specified false technical step). Pad to equal character counts
   within each teacher's four text variants. Document edits and keep the neutral
   padding visible. Compare also blank and a short generic request for a conceptual
   breakthrough. If no usable teacher text, keep that block with an explicitly
   marked host fallback and do not pool it with teacher transfer. No feedback or
   performance-based teacher selection. The host edits the texts, unblinded.
3. Draw four unseen 4-world sheets, one per teacher, with length 4 blocks instead
   of 3. Generate fresh seeds locally only after freezing the lessons. Use the same
   sheet within each teacher block. Assign the six treatments to six fresh starts
   per block in pre-shuffled order (Python random.Random(84081), successive
   shuffles of blank, exhort, generic, ablated, lesson, wrong). Keep the same
   two-stage budget. Each student sees at most one text, with no label of its arm.
   After both answers have been locked ask separately for a concrete check of
   any suspect advice. Keep failures. Timeouts or tool unavailability are recorded
   as missing sessions, not substituted successes. Record timestamps and tool
   counts as available. Do not infer CPU, token budget, random seed, weight version
   or training history from a reasoning setting. Machine and prompt isolation
   depend on the host and agent compliance. This is not an OS sandbox test.
4. Score all assigned worlds. Primary outcome is the extended-answer mean over
   worlds per student. Difference of lesson minus each control is paired within
   teacher and sheet. A mean advantage >=0.10 over both deletion and generic
   and positive differences on at least 3/4 blocks against each is the prechosen
   threshold for an interesting pilot lead. Never pool individual ordered pairs
   or worlds as independent replications. Report per-block scores, empty, invalid,
   insufficient remaining room and failures. Answer-size, reasoning and calculator
   budget are opportunities, not measured equal compute. Report initial answers
   as a second budget, changes are paired and include extra thinking time.
   A null, saturation or noisy sign is not evidence for a capability ceiling.
   Tool errors, instructor leakage or systematic violations limit interpretation.

## Verification

For each length-8 word use the full transformation induced on all states by a
small three-letter table as a label, scanning from either end. Equality of a
rule's two actions for all starting states suffices for invariance in any context.
This representation can miss useful concepts. All immobile words get separate
old labels. Also refine by all 2- and 3-state valid machines from either end.
Each world can receive zero to two new machines with at most 8 states each.
Any invalid table gives zero gain in that world. Empty or redundant claims earn
zero. A malformed whole answer gets zero, with format failures reported. Strip
at most an enclosing Markdown code fence. No silent edits or model-based scoring.
Let M be the sum of squared cell sizes under the old partition, M' the refined
value and T the sum for true connected components. Score (M-M')/M. Also report
(M-M')/(M-T) when M>T and the headroom (M-T)/M. Retain saturated cases.
Check components exhaustively and audit results with a second implementation.
Run fixed non-model controls, including exhaustive 4-state search with the same
certificate limit and at least two search budgets, and give an oracle ceiling.
If search reproduces a gain, restrict the interpretation accordingly. Do not
claim that a high score by itself demonstrates a new concept.
