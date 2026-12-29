# Fixed-menu test of diagnostics, after bead-random-retake

Local plan before menu construction or participant sessions. In the previous study,
calculator permission could change generation, error detection and candidate choice
at once. Here remove generation and vary exactly which diagnostic fields a second
answer can see. This tests a new intervention. It does not identify mediators of the
previous treatment. Pilot participants' submissions had already been observed.

## Menus and ceilings

Take all eight retest sheets in their original blocks. For each world pool every
table submitted on either turn by all four previous participants, including those
that failed. Remove only byte-identical direction/row tuples. Shuffle each menu once
in order using a single Python Random(691117) stream. Do not display authors, timing,
pairing or source arm. Every new response may select zero, one or two table IDs in
each world, with no calculator or code. No invention or editing of candidates.
Use the identical augmented parent, invalid-whole-world and scoring rules of
bead-random-retake. Out-of-range, repeated or malformed choices earn zero for that
world. Malformed whole sheets earn zero. Retain every case. Exhaustively check all
admissible subsets to get a true menu ceiling. Compare also the expected score of a
uniformly sampled pair, the top two by raw individual separation, and the top two
by separation after screening for validity. Resolve ties by ID. The best individual
pair by ranking need not be jointly optimal.

## Design

Eight blocks, four new GPT-6 family Codex sessions per block, inherited default
model, medium, fork_context=false. Identical anonymous menus and instructions in
each block, one initial choice, then after all four answers have been recorded
a new random permutation of four feedback variants over the four slots. Use the
same second turn with a report of fixed layout for each menu, masked fields when
withheld. V is exact legal/illegal from all starts. Q is the individual fraction
separated in the prior cells rounded to five decimals, calculated EVEN IF illegal
and explicitly described as such. No table repairs, no joint gains, no answer
key, no outcome feedback. VQ shows both, N neither. No extra attempts. Preserve
all answers, departures, collection times and self-reported tool counts. The
underlying snapshot, sampling randomness and internal time are inaccessible.
Random assignments are conditional on collected first turns.

## Primary contrasts

Final-four-world mean S per session is primary. Two one-sided within-block
comparisons: VQ minus Q (permission to see validity given raw coverage), VQ minus V
(coverage given validity). Require mean at least 0.10 and randomization p <=0.025
for each corresponding large effect, with ties in the tail, two comparisons at
family level 0.05. Condition on the other two assignments for each comparison.
Under the corresponding sharp null of no effect on any slot and no interference
there are 256 equally likely within-pair reassignments for each comparison. A
failure to pass one criterion leaves the other separately interpretable. No
replacement of failures or inference after missing session returns. Report
first-turn levels, paired changes, number of invalid choices, the other contrasts,
ceilings, empirical gaps to the mechanical selectors, and saturation as descriptive.
These are observations of judgments about a fixed set of earlier submissions,
not evidence of equal metered compute or a new conceptual framework.
