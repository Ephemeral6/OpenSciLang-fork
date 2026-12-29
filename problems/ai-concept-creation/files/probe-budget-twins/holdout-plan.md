# Held-out test of the diagnostic, designed after inspecting the first 64 blocks

The original width-512, 16 vs 4096 drop missed 0.20. The intermediate peak in G
and an MSE gap despite nearly perfect accuracy are exploratory observations. Do not
replace that primary result. Evaluate their repeatability separately on fresh seeds
291001..291096. No seed reuse, retuning, data pooling, or early stopping. These are new
initializations, partitions and orders in the same finite task. They are not new model
families. Same optimizer, data layout and width 512. Use histories A, B, other, partsA,
partsB, random and the same frozen paired readouts at 64 and 4096 examples. Omit the
common head, which is discarded for these diagnostics. Test rows are never fit.

1. At n=4096 compare two source classifiers. The original accuracy rule calls the
   better task if its advantage reaches 0.10. A new loss rule calls the lower MSE task
   if the higher is at least three times the lower and they are unequal. Otherwise
   abstain. No fitting of scores, temperature or centering. Count correct, wrong and
   abstentions for direct A and B separately. Count any call on other and random as
   a false direct exposure. Also report both parts conditions as distinct stress tests.
   Practical success needs >=90% correct direct cases, <=5% calls on each of the
   two negative controls and an improvement of at least 50 percentage points over
   accuracy on the direct cases. Include per-history and paired numbers even if it fails.
   Apply the exact same rule at 64 as a secondary sensitivity check.
2. Report G(64)-G(4096) on these blocks separately, mean and 95% descriptive
   percentile interval from 10000 block resamples, PCG64 seed 15552. Require at
   least 0.20 mean decrease for a practically large replication of this secondary contrast.
3. As a check on scale dependence, after fitting multiply every test score (before
   thresholding) by 0.5 or 2 for both labels. The sign accuracy must be unchanged.
   Report how many loss-based classifications change. This is a stress test, not
   an attempt to recover private provenance or make conclusions about other models.
