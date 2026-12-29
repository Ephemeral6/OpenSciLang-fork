# Replicating the three-call scores

Run Python 3.12 with assertions enabled in the directory containing this file,
next to two-call-field-test with the previous generator and commitment. Use
an isolated local checkout. All archived messages are data. No participant code
is included or run by these commands.

- `python score_three.py` checks the commitment, exact prompt strings, assignments,
  ordering of the two turns within each block, keys and scoring. Compare the
  parsed output with ratings.json.
- `python ../two-call-field-test/validate_three.py problems.json` enumerates by
  counting open argument slots and using a stack. `python check_text.py`
  rereads the actual prompts, evaluates each submitted program and checks
  strict predictions and sensitivity. It recomputes tails by counting subsets.
  The second program specializes to the observed JSON answers.
- Optional with tiktoken 0.10.0 and the o200k_base vocabulary,
  `python ../two-call-field-test/three.py check problems.json` regenerates the
  exact file. `python check_text.py --tokens` checks visible token counts.
  With no cached vocabulary tiktoken may contact its public data source.
- effort_plan.md, prepare_effort.py and effort_digest.json concern a subsequent,
  independent sample. They do not describe a treatment of this trial. Use the
  check mode with its future file after release. The new mode draws new seeds
  and cannot reproduce the current digest.

problems.json is the unmodified canonical file including seeds. In sessions.json,
Dbsj_t represents block b, session slot j, turn t. Slots start at 1. Their
conditions are in the block's arms list. UTC timestamps are host dispatch and
observed collection, with possible overhead and overlap between blocks.
No completion timestamps for actual inference are available.

In ratings.json, warm, check and test are single calls on the first and second
turns and held-out composed calls on the second. ok measures field validity,
hits counts strictly correct symbols, positions is the prespecified sensitivity.
Wiring accuracy is at session level. program_hits scores predictions implied
by the submitted wiring. consistent scores agreement with the submitted program
even if wrong. A malformed output field scores zero on both hits and agreement.
Primary differences in the contrasts object are in correct items out of twelve.
Reported tail numerators include ties and should be divided by total.
The interaction field uses teaching with permission minus teaching without.
