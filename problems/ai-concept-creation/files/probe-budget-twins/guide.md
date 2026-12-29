# Recomputing and inspecting the records

All data here are generated. None come from an external training corpus. Use a separate
working copy if redirecting output. The following commands only read the archived
results and write to standard output. Run them in this directory with Python 3.12
and NumPy 2.5.5. The cross-check also uses PyTorch 2.5.1 on CPU.

```sh
python analysis.py
python precision.py --summary
python holdout.py --summary
python scale.py --summary
python crosscheck.py
```

For training, each of these commands emits a fresh stream to standard output. The
first two include one object per seed and width. The last includes one per seed.
Compare parsed numeric outputs with tolerances. The timing/progress stream of
twins.py is separate. A quick example is `python twins.py --seed 290001`.

```sh
python twins.py
python precision.py
python holdout.py
```

The original streams in that order are blocks.jsonl, precision.jsonl and fresh.jsonl.
The further scale check runs with `python scale.py`. Its output scales.jsonl has
one row per seed and width. Each history contains three residual pairs for original
scores, scores multiplied by [0.5, 2] and signs. The summary reports A, B and
abstain counts in that order. The retrospective calculation uses fresh.jsonl.
precision.py needs blocks.jsonl to check its rerun. A small development run
(`python twins.py --seed 280001 280002`) is separate in dev.jsonl.
The four plan files state the order in which hypotheses were chosen. They are local
notes, not an external registration. No machine-specific binary, saved model or external
service is needed. To recreate an input, read the generator in twins.py and call
`design(seed)`. The PCG64 streams for sample order and initialization are separate.

## Data dictionary

- blocks.jsonl contains styles in partition order, seed, width and runs. Each old count
  is out of 6144 per output. The reference tasks A, B and all components are signals
  in the data, not hidden linguistic directions. For a fitted encoder the original head
  is discarded. For controls without pretraining there is no old count.
- In each run, q is the minimum regularized objective with no color. colors uses the
  order 0, 0.25, 0.5, 1, 2. Each list gives aligned and flipped correct counts (out
  of 3072 agreement cases), their respective mean squared errors and the minimum
  margin for following the color across all 6144 cases. On conflict inputs erase_a is
  the number following A out of 3072 with color set to zero after fitting at scale 2.
  erase_margin is the mean score times A. erase_ties counts exact floating zeros.
  erase_flip counts sign discrepancies over all 6144 compared with fitting without
  color. The primary implementation breaks exact zero ties in favor of +1.
- probes is ordered by 4, 16, 64, 256, 1024, 4096 distinct labeled samples. Each
  record gives counts for A and B on agreement, then A and B on conflict, then
  both mean squared errors on the full test set. Counts before pooling have
  denominator 3072. Sign labels use -1 and +1. analysis.py reports unweighted
  means and block intervals. The order of a three-number interval is the estimate,
  the 2.5th and the 97.5th percentile. The per-width raw and pairs controls reuse
  the same data and are not independent. The sign-reversed label arm checks symmetry.
- precision.jsonl uses the order fit without color, then erase after fitting. Its
  difference is the signed excess of A over B on 3072 conflict cases, zeros
  split evenly. ties and difference follow the seven spacings listed in precision.py.
  The two count arrays in each summary contain A, B and abstain per spacing.
- fresh.jsonl contains per-history results at 64 and 4096 new labels. Each entry
  contains two correct counts out of 6144 followed by pairs of mean squared
  errors at output multipliers 1, 0.5, 2 in that order. In the summary, both
  classifier count vectors and the rows and columns of the paired contingency
  table follow A, B, abstain. The scale changes refer to 0.5 and 2 relative to 1.
- cross.json is the output from the separate autograd and QR check. Small
  discrepancies in computed scores are possible across math libraries, especially
  for ties. No sign threshold in the primary streams was chosen from those checks.
