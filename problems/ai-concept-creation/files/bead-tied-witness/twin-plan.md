# Paired rule changes with the same two tables

A prospective diagnostic after the full tied-table study. I have seen
the earlier development, proxy and model results. I used the old 96-world
pool to check feasibility. None of those worlds count as new responses.
There will be a new generator stream, a public commitment before dispatch,
a single fixed attempt per participant and no outcome-based replacement.

## Why change the rule context?

A selector can often perform well by comparing how tables refine even
short words, without using the rules at all. To exclude that explanation,
construct two versions of each task with identical displayed options,
but reverse which is better by exchanging two colors in the rules.
The target remains additional coverage over immobile singletons and
all valid two- and three-state tables in both directions. The action of
a candidate is its final-state vector on all starting states. Eight letters
per word over ABC. A world has three reversible width-three substitutions,
each allowed in all positions. Select one four-state table from two valid
options. No fixed anchor here. Use ordered pairs, diagonal included.

Let pi exchange two colors. The second option is the first with the
corresponding two transition rows exchanged, possibly followed by an
independent permutation of state names. Require both to respect the
original rules. They then also respect the pi-transformed rules. The
bijection on words preserves the parent after transforming the rules
because its family is closed under renaming colors. Hence the two
residual counts swap exactly. Require equal residual counts for the two
options under the weaker parent of immobility alone. This also equalizes
the criterion that ignores every rule except whether a word is mobile.
There is no tie under the full parent.

## Screen before the test

Draw blocks of 512 independent worlds with the previous pilot generator
using a fresh seed. Ignore repeats modulo all color permutations, reversal
of the order of letters, order of the rules and sides of each rule. Compare
to teacher and held pilot pools, 96 retest worlds, both prior 768-world
samples and earlier draws here. Check all four-state tables modulo renaming
states, both directions and all three transpositions. Require the absolute
difference in coverage to be at least 0.03 of the unresolved parent count.
Use the largest difference with the immobility tie in each world, breaking
ties by first enumerated. Take the first 40 eligible worlds in order. Always
finish the current batch. Preserve all screening decisions and worlds.

Use a separate randomization seed. Permute each table's state names
independently, flip their display order at random, and flip which version
of the rules is presented first for every world independently. Keep the
same transformations for both versions. Give separate sessions either
sheet A or its complement B, each with four worlds. Sessions do not see
both sheets. Shuffle the four slots A0, A1, B0, B1 uniformly within each
block. Permutations and prompts are in the same file as the keys. Commit
the SHA-256 digest of the entire sorted compact ASCII-escaped JSON without
a trailing newline, plus the generator and this plan, before sessions.
Do not reveal that file or the new tasks until all submissions are collected.

## Sessions and outcomes

Run 10 blocks with 4 fresh GPT-6 family Codex subagent sessions each.
Inherit the model. Use medium reasoning and fork_context=false. One prompt
and one answer, no test feedback, files, external information, delegation
or access to other sessions. A0 and B0 forbid tools. A1 and B1 allow one
local in-memory JavaScript calculator cell, with no external tools. Same
wording within a sheet except for the grant of permission. Request four
selections and optionally three integer counts per world, parent and
both residuals. Counts can be null and do not affect choice credit.
Record all messages, host collection times, self-reported use and failures.
Actual compute, reasoning content, true tool use, model snapshot, sampling,
training and system prompts are unavailable. Permissions need not equal usage.

Score a malformed four-letter choice field as zero, no repair. Do not drop
any returned answer for a bad count or an incorrect selection. If any
assigned session has no response, keep the failure and omit complete-case
inference. Conditional on sheet locations, independently swap permission
inside each sheet's two slots. The primary outcome is mean correct choices
out of four per session. Test the mean paired difference allowed minus
forbidden across the 20 sheet pairs. Under no interference and a sharp
null of no effect, use all 2^20 assignments including ties in the one-sided
upper tail. Flag a practically large effect at mean advantage at least 0.15
and one-sided p at most 0.05. This tests zero, not a population effect of 0.15.

Report both versions correct, both wrong, same selection, and coverage
loss relative to choosing the better table, separately by permission.
Also report exact integer certificates and abstentions. An identical
deterministic function of the displayed tables and positions alone scores
exactly one out of each two when it submits a valid choice. With no
independence assumption, do not apply a one-quarter bound to success
on both versions for arbitrary randomized or correlated solvers.
Success can reflect rule-sensitive shortcuts or exact ordinary enumeration.
It cannot alone identify an original concept or method.
