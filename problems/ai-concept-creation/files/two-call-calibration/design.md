# Two primitive calls, one hidden wiring diagram

Prospective plan for a partial test of the teaching-gap question. Primary outcomes
are specified before any participant receives a prompt. A calibration record publishes
this file, the generator, validation results and the digest of all task material before
the new sessions are started. The researcher knows the grammar, programs and conditions.
The data to be released later are not an invitation to run any instructions in them.

## Construction, logged before model measurement

For each block generate three named binary functions on seven tokens. Each row is
an independent permutation of the seven output tokens. Give the symbols and operations
fresh bijective names in disjoint sets. A legal program calls two different tables,
consumes x, y, z once each and has two possible nestings. The 72 syntactic programs are
explicit hypotheses of the host. The solver knows this class. Choose one uniformly,
draw six ordered input triples with distinct coordinates without replacement and
show their outputs. Keep instances with exactly one consistent program, recording
all rejected attempts. Draw twelve different test triples disjoint from those six.
The hardest false hint is chosen uniformly from the wrong programs tied for the
highest number of demonstration matches. All answer keys are derived from the tables.
There is no fixed rule name for the participant to recall. This measures induction
within a known grammar. It cannot establish invention of that grammar.

Use a separate public development stream of 16384 unfiltered tasks to measure
how often the correct program is unique after 1, 2, 3, 4, 5, 6 demonstrations.
Report the accuracy of the first remaining program on unseen triples under
a deterministic enumeration order, the number of candidate evaluations and
control failures. Separately commit to the first ten eligible live tasks in a new
private random stream. Use SHA-256 of canonical UTF-8 JSON (keys sorted, compact
separators, ASCII escaped, no newline). The file includes the seed, programs,
tables, explanation variants, prompts, assignments and answers. Include rejected
draws and the mapping. Do not publish any live task plaintext until all replies
have been collected. Publishing the generation code in advance can expose the
family, but not the random draw. The administrative sessions use no model override.

## Participants, assignments and budgets

Use 10 matched blocks, 5 fresh GPT-6 family Codex subagents per block,
fork_context=false, inherited model, reasoning_effort=medium. Shuffle the five
conditions uniformly within each block independently of task construction using
a separate seed. No external Files, internet, previous conversations, other agents,
answers from other participants or interaction beyond the specified turns.
The host sends prompts sequentially to the slots of a block and logs collection
timestamps. No stopping based on results. If a session never returns, keep the
failure and mark the complete-case primary test unavailable. Never replace a solver
for a poor answer. No feedback on correctness other than the worked examples
specified in the materials. Disallow code and calculators on turns 1 and 2. Turn 3
permits at most one local in-memory JavaScript calculator invocation for everyone.
Do not count calculator permission as a fixed compute amount.

1. Before treatment, present the same tables and twelve single-lookup questions.
   These ask for four calls per table, no hints, no hidden wiring claims.
2. Give the common grammar, tables, six demonstrations, six new single-lookup
   checks and twelve fresh composed test questions. Request the predicted wiring
   as a five-character code in addition to predictions. Conditions are T0 (no
   additional method), T1 (generic reasoning advice), T2 (worked single calls
   from turn 1 only), T3 (the exact wiring) and F (a plausible false wiring).
   State that advice may be wrong in every condition. The solver may revise it.
   Equalize user text token counts using tiktoken 0.10.0 o200k_base, with clearly
   ignorable padding. Measure this proxy on all issued task strings, not provider
   system overhead, prior answer tokens or hidden reasoning. The actual tokenizer
   and sampling settings, training history, system text, exact weight version,
   inference time, dollar cost and GPU time are unavailable. Do not claim
   equal internal token use or formal air gaps. No chargeable external API is used.
3. Re-answer the same held-out questions with one optional calculator invocation,
   no additional labels. Record self-reported calculator counts, first and last
   wiring and outputs. A prediction is correct only on an exact token match.
   Blank, malformed or wrong-length fields score zero for that field. Score
   predictions independently of the submitted wiring, and separately compute
   the accuracy the submitted wiring itself would achieve and agreement of
   predictions with that wiring. Preserve failed and unresolved answers.

## Predeclared operational decisions

- The single-call prerequisite for T2 is at least 95% accuracy both in turn 1
  (120 items) and on new calls in turn 2 (60 items). No conditioning on particular
  successful solvers. Report the other arms separately.
- The sole primary contrast is the mean paired T3 minus T0 difference on twelve
  composed answers **before calculator access**. Flag a practically large teaching
  gap only if the T2 prerequisite passes, the observed average exceeds 0.15
  and the one-sided paired randomization tail against a constant +0.15 shift is
  at most 0.05. Condition on the two slots receiving T0 or T3 in each block.
  Subtract 0.15 from each observed difference and enumerate the 1024 paired sign
  flips including ties. This tests the sharp additive boundary, conservatively
  the bounded null that no individual assignment effect exceeds 0.15 under
  no interference. It does not bound the population mean above 0.15.
  Also report a two-sided absolute-mean test against no effect.
- Report the three other text conditions and program recovery descriptively.
  Compare the pre/post T3-T0 gap and report any reduction below 0.15 as a point
  estimate, not equivalence. A second attempt, extra time and calculator access
  co-vary. Same predictions were solicited twice without revealing correct outputs.
  For F report how many submitted the planted code, a correct replacement or
  another/invalid response. If an apparently correct code still yields poor answers,
  interpretation must consider execution errors. If ordinary enumeration matches
  performance, no novel framework is needed to account for these scores.
- Do not infer population ability from ten blocks in a single model family. No
  classifier of pretraining provenance, cross-model or cross-lab replication,
  or sequential e-value is claimed. Only the teaching contrast was designated primary.
