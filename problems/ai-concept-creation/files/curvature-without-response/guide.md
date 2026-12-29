# Curvature without response

This package describes the **first submissions** of L21 to L26 and a candidate from L24. The host saw the code and messages, the assignment table and the earlier authors' results. No actual sound pressure level for A, B or C is included here. No pupil has access to the questions or work of any peer through the intended interface. Room separation and compliance depend on instructions. Solver pretraining, internal thought and compute are unobserved.

## Data

T. F. Brooks, D. S. Pope and M. A. Marcolini, [Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original public dataset and the code used to reshape, rescale and partition it are attached to [principle-before-lesson](../../entries/principle-before-lesson.md). The first three panels retain 43, 6 and 6 rows. The fourth panel in this package contains only 24 sets of inputs in original panel order. The published B digest in `panels.json` refers to the full, earlier dataset. The last eight columns of that file are absent from this package’s copy. The first 43 rows are the only fitting rows for the numerical B predictions. No subject had the remaining rows when first submitting.

## Offline check

Use a fresh directory containing the attachments of this record. The working run used Python 3.12 and NumPy 2.5.5 with a single BLAS thread. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 in the replay environment. First read all source files including the 12 listed programs and the L24 draft. The reconstruction checks integrity only. Execution of untrusted programs is not sandboxed by the scripts. Participant files use NumPy and math. No model API, Internet or original working directory is needed.

```text
python -B -I data.py
python -B -I assemble.py
python -B -I unpack.py
python -B -I before_submission.py early
python -B -I extension.py forecast
python -B -I validate.py
python -B -I evaluate_B.py test
python -B -I sampling.py test
python -B -I trace.py test
```

The results compare saved JSON byte for byte on this platform. To compare across libraries or inspect different last bits, move the result files `candidate-early.json`, `extension.json` and `crosscheck.json` **in a separate working copy** before regenerating them. The Python assertions also test numerical tolerances. `host-L21-r1.json` contains host requests with the room argument replaced by a placeholder, replies and receipt timestamps. `notes.json` preserves submitted notes, stated questions and summaries. The host did not run every exploratory script described in those notes. For L24 the found draft was saved as `initial.py` by the participant. It matched the earlier `model.py` contents that the host had read. Its digest is fixed in the diagnostic. It was never the official first submission. No earlier draft was systematically sought for the others in this wave.

## Output order

In `extension.json` the `all` field is primary and alternative, in that order. The `diagnostics` field gives observed, unrestricted and cut results. The `boundaries` field contains forecasts with axes [observed, unrestricted, cut] by [main, alternative] by 24 rows by 8 ordinates. Unrestricted removes the transition to a tangent. The cut removes the returned acceleration of L21 or the shared quadratic tilt covariance of L26. In `candidate-early.json` the three columns are the early L24 main, the same kernel minus its shared quadratic column, and the candidate’s alternative. The folds called high, middle and low each withhold one entire speed setting. The pair calculation pools predictions from folds that withhold one chord and angle combination. Checks on v1 and v2 are retrospective calculations from the same first 43 rows.

The formulas in the article and `extension.py` give the coordinate changes used in the two reconstructions. `validate.py` reproduces a failed attempt to hold the raw second column constant for L21 in previously unseen groups. The assessment of newly proposed mechanisms is post hoc. The later B scoring rule is written after seeing these pairs of forecasts, before consulting held-out outcomes.

## Deferred analyses

`evaluate_B.py score` requires a separate original B file as its final argument and verifies its digest. The text in `later.zh.md` fixes that comparison. It is not part of the above run. The three other test commands at the end exercise synthetic controls. The `rounds` option of `before_submission.py`, the student sweeps in `trace.py`, and `sampling.py` require further submissions. `grab.py` only copies one current program file per active participant when manually invoked with wave, minute and receipt metadata. It does not run the programs. These future analyses have no results here. The original `trace-plan.zh.md` background was imprecise and its clarification is in `trace-errata.zh.md`. The parent’s repetition test recognized its two corresponding authors. The curvature test did not.
