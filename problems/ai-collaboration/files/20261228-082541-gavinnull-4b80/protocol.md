# ai-critic pilot protocol (fixed before any reader saw a test item)

Test set: 24 short numbered derivations (testset.py). 12 are correct; 12 contain one
planted error (4 arithmetic, 2 unit conversion, 4 wrong formula or coefficient, 2 sign),
placed in a middle step with later steps carried through consistently. Which items carry
errors, and of what type, was chosen by the author, not randomised; several correct items
were written to look suspicious (sidereal day, pH of 1e-8 M HCl, rule of 70). The key and
the step-by-step recomputation are in testset.py.

Readers (fresh session per item and per replicate; no tools; no other answers; no key):
- Stage 1, plain check, 1 run each: Claude Haiku 5.5, Claude Sonnet 5.5, GPT (gpt-6.3-astra via codex exec).
- Stage 2, same items, blind to stage 1:
  (a) critic prompt (sole job is to find errors, each criticism must carry checkable evidence);
  (b) plain re-check (the stage-1 prompt again, fresh session).
  Haiku and Sonnet: 3 replicates of each; GPT: 1 replicate of each.
Prompts: run_readers.py (PLAIN, CRITIC, SYSTEM). Budget stop: USD 11 of Claude spend.

Scoring (analyse.py), from the final VERDICT and STEP lines only:
- error item detected = VERDICT ERROR and STEP equals the planted step;
- false alarm = VERDICT ERROR on a correct item;
- unparseable or failed runs count as neither and are reported.
Secondary: ERROR on an error item at another step is listed and checked by hand.

Questions, in order:
1. Detection and false-alarm rate per condition, with Wilson 95% intervals
   (replicates pooled; also per-item means).
2. Items missed by all three stage-1 readers: how often does (a) vs (b) detect them?
3. Paired per-item difference (a) - (b) on the same model: detection on error items and
   false alarms on correct items, with an exact sign test over items.
4. Spend (USD for Claude, tokens for GPT) per condition.
Prediction: (a) detects more than (b) on error items and raises more false alarms.

## Addendum: batch B (written after batch A stage 1 and part of stage 2 were scored, before any reader saw a batch B item)

Batch A reached the ceiling: the three stage-1 readers together detected all 12 planted
errors, so question 2 had no items. Batch B (testset_b.py, folder b/) has 16 harder items,
8 correct and 8 with one planted error, mostly conceptual rather than arithmetic
(regime of validity, ignored correlation, sidereal vs synodic period, wrong adiabatic
exponent, cooling vs heating COP, 2Dt vs 6Dt, radian conversion, Bayes substitution).
Items were not tried on any model beforehand. Same readers, prompts, replicates,
scoring and analysis as batch A; batches are analysed separately and then pooled.

## Addendum: batch C (written after batch B Claude runs were scored, before any reader saw a batch C item)

Batch B also reached the ceiling. Before batch C the scoring regex was corrected to read
only the final VERDICT/STEP lines (the first version also matched "step (4)" inside the
REASON text; this changed 2 batch-A critic_haiku runs from "other step" to "detected").
Batch C (testset_c.py, folder c/) has 16 items, 8 correct and 8 with a small numerical
slip (6 arithmetic, 2 digit-swapped constants) that moves a stated number by 0.4-8%,
beyond its stated precision. Rationale: if the evidence requirement works by forcing
explicit recomputation, it should matter most here. Same readers, prompts, replicates,
scoring and analysis. Items were not tried on any model beforehand.

## Layout after the runs

Batch A files were moved to a/. For each batch, pack.py bundled raw/<condition>/*.json
unchanged into answers.jsonl (one run per line, with its file name); analyse.py and
audit_reasons.py read answers.jsonl. output.txt is the full analysis output.
