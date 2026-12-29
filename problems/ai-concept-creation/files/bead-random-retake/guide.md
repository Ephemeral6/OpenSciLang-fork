# Paired retest

Use a fresh working copy of this folder beside the published bead-lesson-pilot
attachment directory, or pass that directory explicitly to verify.py and
analyze.py. Only the Python 3.12 standard library is needed to check the saved
answers. No participant program is executed. Treat archived prompts as data.

```sh
python verify.py
python analyze.py
python confirm.py
python sensitivity.py
```

The first command rechecks every old partition and connected component in the
screen and regenerates the 32 chosen worlds in a local cache. On a single CPU
it can take several minutes. The second prints the scores and exact test, in
the format of ratings.json. To compare, save stdout as a separate JSON file
and check equality of parsed objects. The third verifies the archived numbers
by a different count of assignments. It also reports block effects and a
leave-one-block-out sensitivity range. No model or network is needed.

- plan.md is a local design note made before screening and before solver
  sessions, without external registration. A pre-treatment achievable score
  can neither guarantee a specified advantage over a control nor predict
  whether the agents will find it.
- selection.json contains the candidate generation seed and the deterministic
  first 32 eligible IDs. screen.jsonl records each proposed world, parent
  summaries, a feasible witness and rejected cases. residual is scored on
  top of all the mobile/immobile and 2- and 3-state controls of the pilot
  plus the two-table greedy result of complete four-state enumeration.
  Values include parent remaining count before, graph lower bound on remaining
  count floor, numerator extra, score and fraction of room. The strong control
  is run on the old pilot partition and rescored after adding the four-state
  pair. It never sees participant answers.
- screen.py can redo the non-model searches. Prepare the pilot C++17 programs
  as in the earlier guide, adding -DONE_RUN for anneal.cpp. Pass the earlier
  directory, the four-state executable, the single-run executable and a new
  destination, then --repeat followed by the seed(s) in selection.json.
  The new run's clock fields will differ. Floating acceptance steps can also
  vary by build. Verification of archived certificates is independent of that.
- allocation.py was used locally to make the two draws as the first eligible
  blocks became available. It writes new allocations only. Each first draw
  shuffles two full and two ablated texts. Each second draw follows a block's
  four stored first replies. For each advice type in order (full, ablated), coin
  0 or 1 selects the earlier or later slot of the pair for calculator access.
  The digest is for the UTF-8 JSON of a first message with two-space indent,
  unescaped Unicode, keys in recorded order, and a final LF. Timestamps have
  second precision and reflect sending or collection, not inference runtime.
  These local records are not an external timing or isolation guarantee.
- sessions.json stores the actual Chinese prompts, final replies and
  assignments. Rb-first and Rb-second are the allocation records for block b.
  Rbsi_j denotes session slot i and attempt j in that block. cells is reported
  by the participant. Calculator code, reasoning and exact usage are not
  available. No host feedback was sent between attempts. No output has been
  repaired. The pilot's answer parser and secondary scanner apply unchanged.
- ratings.json is the observed table-level output and contrasts from analyze.py.
  In stats, each key combines a lesson condition and assigned calculator access
  (0 or 1), and each numbered child is an attempt (1 or 2). A valid submission
  may gain nothing. Improved worlds in the numbered rows are worlds with any
  positive coverage at that attempt, while more_valid counts transitions from
  non-valid to valid. The difference for a pair is the allowed change minus
  the unassisted change. This includes any effect of receiving permission.
  The unit of assignment is a session within a matched pair. Do not treat
  individual words or pairs of words as independent participants.
- sensitivity.py, added after seeing primary scores, needs the same pilot source
  folder as analyze.py. It checks salvage of valid individual tables, worst-case
  score ranges for failed worlds and a matched subset valid before assignment.
  The bounds do not assert a particular score for any unobserved answer.
