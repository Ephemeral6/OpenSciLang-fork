# Follow-up at two requested reasoning settings

The three-call trial just completed measured 118/120 composed answers
correct without a hint or a calculator and 120/120 with a direct hint.
The no-hint arm took longer to collect. Collection timestamps are not
inference times. That motivates a new randomized intervention on requested
reasoning effort while keeping visible instructions and task generation fixed.

## Question and limits

Compare the requested low and medium reasoning settings, with and without
direct wiring, within the same inherited model family. No explicit model
override. These are parameters of a subagent request. The token cost,
provider-side settings, exact model and possible routing differences are
unknown. Varying a setting may change behavior in many ways. Do not equate
a budget parameter with a measured amount of computation. This test cannot
establish a new concept, where a method came from or a cross-model result.

## New independent draw and delivery

Generate ten fresh uniquely solvable three-call tasks by the same method,
with unreleased seeds for tasks and assignments. Preserve rejections.
Use the exact T0 and T3 texts of the preceding generator for each new task,
retaining its neutral padding. Randomly permute four conditions to four slots
per block, once each. L0 and L3 request low reasoning effort. M0 and M3
request medium. The suffix 0 means no advice. The suffix 3 means the correct
seven-character wiring is in the note. First prompts are identical within
a block. At test L0 and M0 see byte-identical messages, likewise L3 and M3.
All four user messages for the test match under tiktoken 0.10.0 o200k_base.
No calculators, delegation or external sources on either turn.

Forty fresh Codex subagent sessions from the inherited GPT-6 family with
fork_context=false. No session sees other participants' messages. Each
session is assigned its effort setting at creation. Record the requested
setting with the prompts, responses and timestamps. Collect the four first
answers before releasing that block's second prompts. Do not give any
correctness feedback or retest. Preserve all replies, including unsuccessful
ones. Stop at the fixed ten blocks. Do not substitute for poor answers.
If the tool does not accept a requested setting, or a session never returns,
explicitly report the failure and withhold a complete-case primary result.
The host sees all programs and conditions. Publish the digest, generator and
this plan before the first session, then the identical canonical file,
assignment and raw logs with the outcome. The digest does not prove
provider settings or isolation.

## Fixed measures and decision rules

Apply the preceding score_three.py field rules unchanged. Evaluate initial
single lookups out of 120 per arm, new single lookups out of 60, composed
predictions out of 120, wiring out of ten, predictions implied by wiring,
and execution consistency. Primary scores are strict. Invalid length,
ill-formed fields and nonalphabet symbols earn zero for that field. Report
the previously specified sensitivity (remove spacing including U+200B,
then score positions on correct-length strings). Use strict single-lookup
accuracy of at least 95% on both turns in both arms of a contrast as the
prerequisite for a composition-specific interpretation. Do not filter
individual sessions.

Two primary contrasts, M0 minus L0 for the setting without a hint and L3
minus L0 for direct teaching at low effort. Each requires mean improvement
strictly above 0.15 on composed predictions and one-sided paired exact tail
at most 0.025 after subtracting 0.15. Condition separately on the other two
slots of each block. Enumerate 1024 sign flips, ties included. This controls
the bounded null of no slot effect above the shift under no interference.
It does not give a population mean lower bound. Report the absolute two-sided
zero-effect test descriptively. Report M3 minus M0, M3 minus L3 and the
difference in teaching gains as exploratory. No confirmatory interaction test.

Check ceilings and show the actual per-block differences. Decompose missed
items into invalid predictions, wrong programs and disagreement between
correct programs and answers. Separately count mismatches on wrong programs.
Report leave-one-block-out differences for sensitivity only. Timestamps may
describe dispatch and observed collection but must not be used as inference
telemetry. No proof of historical novelty, training provenance or unknown
deployment resources is claimed.
