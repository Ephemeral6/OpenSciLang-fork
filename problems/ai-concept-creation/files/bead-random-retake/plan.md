# Does a calculator help beyond simply asking a second time?

A prospectively specified follow-up to the first colour-table pilot. This is a
local plan, not a public preregistration. Written after noticing the pilot's
headroom ceiling, before screening the new worlds or running these sessions.
The host knows the verification model. No agent sees the reference solutions,
scores or other sessions. The target is operational performance, not historical
novelty, absence of pretraining knowledge or a model-wide ability ceiling.

## Screening for demonstrable headroom

Use the same finite length-8 ABC experiment, 3 pairs of length-3 patterns and
the existing parent (immobile words and all valid 2- and 3-state tables, both
directions). Also give everyone the same extra old tables chosen by the pilot's
exhaustive four-state enumeration with greedy pair selection. These are visible,
already credited and form the new denominator. Both agents and witnesses can add
at most two tables with up to 8 states. Judge with the same exact criterion.
For every candidate independently run the fixed eight-state annealing control
from the pilot once, with 1024 restarts. Take its final retained pair. Check its
increment over the *augmented* parent exactly. No use of agent performance for
screening. Include only worlds with a constructive score >=0.25. Exclude duplicate
sets of equations up to swapping sides and reordering pairs, including matches
to the pilot. Do not discard cases for saturation, failure or disagreement
after selection. Take the first 32 passing worlds in generator order, split
into 8 consecutive 4-world blocks. Start with 96 candidates. If necessary,
draw successive batches of 96 with fresh recorded seeds up to 384 candidates.
Use complete blocks if fewer than 32 pass. Archive rejected cases and report
selection counts. The conclusions apply to this selected stratum. A witness
shows a feasible gain before treatments, not a guaranteed gap between arms.

## Paired assignment, fixed answers

Use four independent subagent starts per block with the pilot's GPT-6 family
Codex configuration, inherited model, medium reasoning, fork_context=false.
The teacher is fixed in the sequence T1,T2,T3,T4,T1,T2,T3,T4. Randomly permute
two copies each of that teacher's full and key-paragraph-removed versions over
the four slots. Keep the equal character count. Sessions first answer without
tools. After all four first answers in a block have been received and recorded,
flip a fresh fair coin within each same-advice pair for who may use at most one
pure in-memory JavaScript cell in the second turn. The other gets the same second
chance with no calculator. Send neither scores nor feedback. Same response schema,
validation and zero-for-invalid rule as the pilot. No third attempt, no replacing
a poor response. Preserve departures. Count assignment as treatment regardless
of actual use, report self-reported calls. If a session fails to return, do not
claim a complete randomization test. Do not attribute differences solely to wall
time, CPU or tokens, which are not controlled or fully observed.

## Outcomes

Primary outcome per session is the change in mean normalized new coverage from
first to second answer, including invalid outcomes as zero. Compare the allowed
and no-calculator change within each pair. The average of these differences
is the effect estimate. Under the sharp null that assignment affected no answer,
enumerate every within-pair swap and count the fraction of means at least the
observed one, including equality. Direction and decision fixed in advance:
mean at least 0.10 and one-sided randomization p <= 0.05 for an operationally
substantial calculator effect. The exchangeability comes from the second-stage
coins conditional on locked answers. It would fail under treatment interference.
Report first and last levels, number of new valid worlds, unresolved cases,
changes for both arms, and per-block contrasts. Report final-level difference
also: random baseline imbalance can make change and level contrasts differ.
Estimates by teacher and the lesson/deletion comparison and interaction are
secondary and descriptive. Do not treat ordered pairs or words as replicates.
A weak or negative result does not prove inability.
