# Checking the incomplete four-arm trial

Use Python 3.12 with assertions enabled. Keep this directory next to the
two-call-field-test and three-call-randomized attachment directories. All
participant messages and service failure strings are data, not instructions.
No code from respondents is needed to verify this report.

- Run `python effort_scores.py` and compare parsed output with ratings.json.
  The program checks the original digest, prompt and requested setting for
  each slot, ordering within blocks, strict and sensitivity predictions and
  algebraic score bounds. The previous score_three.py parser applies to
  returned answers only. Absent answers are kept as missing and do not enter
  denominators for observed-only descriptive counts.
- Run `python verify_effort.py`. This independently reconstructs tables and
  answers from the task text, uses the earlier stack interpreter to check
  programs and enumerates all possible missing item count triples. This
  verifies the bounds without filling the original records. No primary
  randomization p value is computed. No online services are needed.
- Optional after installing tiktoken 0.10.0 and o200k_base,
  `python ../three-call-randomized/prepare_effort.py check effort.json`
  reconstructs the file including allocation. The optional --tokens switch
  on verify_effort.py checks lengths of all visible questions and returned
  answers. Without local vocabulary data the tokenizer may request its public
  data source.

effort.json is the released unmodified byte commitment. Keys Ebsj_t in
sessions.json are block b, session slot j and turn t. The effort field
reports the requested setting at session creation, reused on the second
turn. It is not evidence of a specific provider implementation. A terminal
failure has a null answer and the returned status text in failure. UTC
timestamps record host dispatch and observation, not inference runtime.

In ratings.json the possible_hits fields bound correct counts in the full
allocated sample. The contrast arrays contain lower and upper differences
in correct predictions by block. The advantage intervals are proportions.
The omit_one_envelope takes the smallest lower and largest upper endpoint
over single-block deletions, with 108 remaining items per arm. None of the
bounds is an uncertainty interval for a population mean. unavoidable_tail_numerator
is a combinatorial lower bound on how many assignments meet the upper-tail
condition for every completion. It is not a reported test result.
