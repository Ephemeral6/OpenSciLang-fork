# Distinguishing tied candidates with a witness

Exploratory motivation. In bead-feedback-choice the eight valid pairs
sharing a positive displayed value never gained over the better single
table. After observing this I searched the 96 worlds in the previous
retest pool with four-state candidates and the weaker parent (only the
two- and three-state tables plus immobile singletons). Exact ties with a
positive joint gain occurred frequently under this change. These 96
development worlds will not serve as new measurements.

Local plan before new world generation or participant responses. This
plan is not an external registration. The host sees the full tables and
all keys. The question is whether a deliberately informative observation
helps a fresh solver recognize complementarity, and how often an ordinary
uniformly drawn observation would be informative. This is a finite choice
task. No new table construction or historical novelty can be inferred.

## World screen

Use the previous length-eight strings on ABC, three bidirectional width-three
rules, same old two- and three-state parent in both directions, no added
four-state parent. Take 768 worlds from Random(4913841) in the original
generator. Skip unordered rule duplicates of teacher, held or the 96 retest
worlds and any earlier world in this stream. Retain the full screen.

For each world enumerate all four-state transition tables modulo renaming
of internal states, in both directions. Among valid tables keep those that
reduce the parent unresolved count M. Group by exact integer reduction.
Within a group compare the induced refinements of the parent. For each group
with at least two distinct refinements, take the pair of refinements with
the largest joint coverage, breaking ties by larger size of the larger class
and then first in the deterministic enumeration. Call the larger class A,
the other B. Require two distinct tables in A. Take an anchor in A, a second
table in A, and a table in B such that the two options have the same reading
direction. They must be the first eligible triple in enumeration order.
All three single scores are therefore equal. Exactly one option produces
any additional separation over the anchor. Require this difference to be
at least 0.03 of M. Use the qualifying triple with the largest additional
separation, then the largest single score, then first encountered. Take the
first 40 eligible worlds. If there are fewer, continue the stream in batches
of 768 without lowering the threshold. Do not use solver outcomes to screen.

## Contrasts

Make ten sheets of four worlds in selection order. Uniformly permute the
state names of each table independently. Independently flip the presentation
of the two options in every world, using a random seed. In each world, draw
an ordered pair of words uniformly with replacement from all words sharing
the old labels and the anchor label (including self-pairs as in scoring).
Condition the draw separately on the two possibilities below. This can be
done by drawing uniformly over all ordered pairs and rejecting if the labels
do not match, or by an equivalent size-weighted cell sampler.

- W draws a pair separated by the genuinely complementary option. Select a
  starting state uniformly among those revealing the difference.
- N draws a pair not separated by the complementary option. Select a starting
  state uniformly from the four. Both options therefore agree on the pair.

Only show two words and a starting state along with the fact that old and
anchor labels agree. No outcomes, separation labels or treatment labels.
Show the same instructions in both arms, explaining that the pair might
be uninformative. The complete report is available only on the second turn.
Both groups have to predict the best option and provide four terminal digits
per world for the two options on the two words at that starting state.
This tests a sufficient witness versus an uninformative observation. It does
not isolate the separate costs of word choice and starting-state choice.
Report the probability of a useful pair from unconditioned old-and-anchor
pairs as additional gain count divided by remaining count. For a random
starting state use the average number of revealing starts divided by four,
computed by exact single-start partition counts. Words that are separated
at several starts count only once for the full-vector probability.

## Sessions, budget and scoring

Two fresh GPT-6 family Codex subagent sessions per sheet, no model override,
medium reasoning, fork_context=false. First choose an option on each of the
four worlds from the full tables, rules, parent description, identical score
per triple and the uniqueness promise. No tools, files, other sessions,
external services or feedback on correctness. After locking both replies
by digest, randomize W versus N using a fresh independent fair bit in
each block. One more attempt, no tools. All 20 sessions, two turns, no
replacement. Preserve replies, times, self-reported calls and failures.
Internal settings, usage and model snapshot are not observed.

Primary outcome is the fraction of four best options selected on the final
turn. Score a malformed four-character choice field as zero, independently
of auxiliary traces. No correction after seeing an answer. A malformed
trace receives zero on that world. Missing complete sessions preclude
the primary test. Under no interference and the sharp null of no effect
on any slot, enumerate 1024 within-block swaps. Count ties in the upper
tail. Call the effect large if the W minus N mean is at least +0.15 and
the one-sided exact p is at most 0.05. This test concerns zero effects,
not a bound on the population mean. Also report initial levels, change
difference, trace accuracy, gains weighted by actual coverage, theoretical
room, and the oracle and uniform-choice references. Account for saturation
and the use of a deliberately helpful witness. This experiment does not
test a solver's unaided ability to find a witness.
