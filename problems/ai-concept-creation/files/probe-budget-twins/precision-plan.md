# Supplemental calibration, specified after development cases

The two development seeds showed small margins after color erasure and a spurious
choice on exact ties for the full pair-product representation. The original protocol
and counts are retained. Before reading main outcomes, add a separately marked
sensitivity check. Refit the common output at color scale 2. Probe with color erased,
round the *score* to the nearest multiple of 0 (unrounded), 1e-10, 1e-5, 1e-4,
1e-3, 2e-3, 1e-2. On zero count half a success for each rule. Classify by the same
0.10 difference as before. Include a stricter rule that abstains unless the difference
reaches 0.90. Report false source calls for controls, not only correct decisions.
Rounding is a deterministic diagnostic of scale sensitivity, not a model of any API.
Recompute for all main seeds and both widths. Check erasure against the model trained
without color, which avoids the scale penalty. Analytical symmetry predicts exactly
0 for every disagreement score of the raw and all-products controls in exact arithmetic.
Measure sign errors with and without the dead zone.

Independently cross-check the pretraining gradients, weight histories and selected
ridge solutions using PyTorch autograd and an augmented least-squares solve. Fix
seed 290001, both widths and the A / B / other histories. Require maximum prediction
error below 1e-6 on the two primary probe budgets and no differences in the
corresponding test counts. A failure is reported, not used to select a different seed.
This is an implementation check, not a second study of independent populations.
