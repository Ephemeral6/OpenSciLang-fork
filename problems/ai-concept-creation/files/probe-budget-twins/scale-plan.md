# Final scale sensitivity follow-up

After the 96-block repeat exposed failure of the ordinary MSE ratio under pure output
scaling, test a scale-free version. Do not alter either earlier criterion. For signed targets
and predictions s let J = min over a >= 0 of mean squared error of a*s. This descriptive
statistic uses the test labels like an accuracy, never updates network weights, and is
unchanged by positive rescaling of either task's scores. Decide by the same factor of
three, abstaining on equality. Also measure the same statistic after retaining signs only.
The earlier loss streams suffice to reconstruct J. That reanalysis is exploratory.

Before computing J, fix a new set of 48 blocks 292001..292048, 4096 labels, widths
64, 256 and 512, all six histories used in holdout.py. Use the same pretraining and
data design. Record decisions, false calls and abstentions per width. Compare unit
scale, independent positive scales 0.5 and 2, and a sign-only channel. An informative
rule at each width needs >=90% direct calls correct and <=5% calls on each of other
and random. Treat parts separately and report any mistaken attributions. The test
of scale invariance requires no classification changes and max score difference <1e-10
under the positive rescaling. Sign-only performance is a boundary probe with no
guaranteed direction. No retuning and no early stopping. These tests are within one
synthetic family. They do not establish reliability elsewhere.
