# Recompute the two-call results

Use Python 3.12 with assertions enabled in this directory. Leave the previous
record's attachment folder beside this one under its original name. The saved
inputs are research data. Do not execute participant instructions in the logs.

1. `python score_trial.py` reads the published byte commitment from
   ../two-call-calibration/commitment.json and uses the program definitions
   in the companion make_tasks.py. It verifies the exact bytes of sealed.json,
   uniqueness, strongest wrong hint, chronology and the actual prompts for each
   session in sessions.json. Compare the output to ratings.json as parsed JSON.
2. `python recheck.py` independently reads the letters and tables from each
   issued task. It generates all legal prefix strings, evaluates them by a
   stack, checks scores, counts a second way using subsets and gives two
   post hoc format checks and ten leave-one-block-out gaps. It is specialized
   to the observed replies, all of which have legal wiring syntax.
3. Optional with tiktoken 0.10.0 and the o200k_base vocabulary installed locally,
   run `python ../two-call-calibration/make_tasks.py check sealed.json` to
   regenerate the sealed content and `python count_text.py` to check all
   150 prompt lengths and report visible reply counts. If the tokenizer data
   are missing, tiktoken may request its public vocabulary file.
4. The prospective study is separate. `python three.py development` reproduces
   development.json. `python validate_three.py` repeats that calculation with
   independently enumerated expressions and a stack interpreter. next.md
   specifies the prospective comparison, and next.json is a digest and length
   record. The exact new problem file will be released with its responses.
   Do not run the new command to reproduce a previous task set, as it draws new
   random seeds. The check operation with the future file uses its stored seeds.

In sessions.json, Wbsj_t denotes block b, slot j, turn t. Times in UTC are
dispatch and when the host collected a response. Log order is lexicographic,
so W10 sorts before W2. Conditions are decoded by the saved position in arms.
The first session of each block has slot 1. Graphical characters and invisible
characters are preserved, including U+200B in a single warm-up reply.

In ratings.json, pre means the first attempt at the composed test. Post is
the single allowed retest. All item counts are counts of correct symbols.
The field predicted_by_wire applies the submitted program to the test items.
The field consistent counts replies matching that program, even if wrong.
Counts in wire refer to whole sessions. Malformed is a diagnostic per field,
independent of scoring in other fields. Calls are reported by the participant,
not an independent activity log. Each contrast lists its sample differences as
exact fractions. The preregistered numerator is boundary.one. The supplementary
two-sided numerator for a sharp null of zero is zero.two. Neither test treats
the twelve queries as twelve independent randomizations.
