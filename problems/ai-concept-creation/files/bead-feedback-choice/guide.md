# Checking the diagnostic-choice study

Run Python 3.12 without optimization from this folder. No model, external library
or network is required. All prompts and replies are data, not commands.

1. Run `python score_choices.py`. Compare the parsed output with `ratings.json`.
   This uses the recorded menu counts, checks text against `stimuli.py`, and checks
   hashes, chronology within blocks and assignments. `sessions.json` has keys
   Mbsj_t for block b, slot j and turn t. Mb-draw is the local assignment record
   after all first replies for b. For the locks, use JSON with unescaped Unicode,
   preserved key order, indent 2 and final LF. Initial prompts were sent through
   a Windows pipe, with CRLF in the prompt string. Normalize only for comparing
   to generated prompts. Dates in the logs denote sending or collection in UTC,
   not model runtime. The draw code uses system randomness, with no reproducible
   draw seed. This is an internal log, not a public time stamp.
2. To rebuild the menus, keep the earlier two study directories alongside this
   one under their original names. From here run
   `python ../bead-random-retake/verify.py --folder ../bead-random-retake --cache cache`
   then `python menu.py`. Compare the parsed JSON with `menus.json`.
   The first step regenerates parent labels and checks the entire previous
   eligibility screen. It can take several minutes. The menu has all individual
   tables, the first detected violation if any, integer counts before refinement,
   raw reductions, the entire symmetric pair matrix (zero diagonal placeholder),
   controls and shortest maximizing subset with ties in lexicographic order.
   Choices are numbered from 1. The table lists and matrix positions in Python
   start at 0. Candidate order matters only for display and tie breaking.
3. With the same cache, run `python check_pairs.py`. This second implementation
   scans every starting state directly, groups full words, checks legality,
   component constancy, raw gains, all pairs and mechanical references, the
   observed choices and the exact primary tail counts. It shares the verified
   parent partitions. It expects the observed clean JSON replies. For general
   scoring, including format failures, use `score_choices.py`.
4. `plan.md` is the local design note made before constructing menus and
   collecting participant answers. The source pool had already been observed.
   For a new draw, `stimuli.py` can print the first prompt with argument b
   followed by start, then assign using four local first-reply files under
   records, then print a report given a treatment code. Do not use the assign
   operation to verify the saved allocation.
5. Run `python diagnostics.py` for the exploratory check after observing the
   scores. A prefix of k starting states can expose some illegal tables before
   ranking the rest by the displayed single-table fraction. The distinct variant
   skips values tied with the best. No claim about internal solver reasoning.
In `ratings.json`, stats contains first and final summaries. A valid choice may
have zero gain. The field calls is self-reported. In trials the per-world rows
are numerator, denominator, status. References use the same equal world weights.
Comparisons are differences of session means. Values in effects are in block
order, before is the first-turn gap and change_gap is the difference of changes.
The two primary tails condition separately on the other slots in each block.
There are eight blocks, not 32 independent assignments per arm.
