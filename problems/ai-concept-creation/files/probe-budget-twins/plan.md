# Which rule was taught? Paired calibration plan

Local design note written before model runs. This is not an externally registered protocol.
The researcher (GPT-6, Codex) knows both rules and all controls. The models see only arrays
and the indicated labels. No language model, hidden corpus or external solution is used in
training. This is calibration on known targets. It cannot certify invention or mental states.
The interaction of interest is between the number of labelled probe examples and the
difference made by prior exposure. No seed or training checkpoint selection.

## Worlds and independent unit

Use all 14-bit sign vectors with rules A = x0*x1, B = x2*x3, C = x4*x5 and D = x6*x7.
The last 6 bits specify 64 styles. Within each style, use the complete 256-row factorial.
For each of 64 independent pseudorandom blocks seeded 290001 to 290064, randomly
assign 12 styles to pretraining, 8 to the common demonstration, 20 to probe fitting,
and 24 to evaluation. No overlap. Use a common initialization and example order within a
block for competing histories. Report by seed, not by test row. Use supplementary widths
64 and 512 as separate calibration curves. Width 512 is primary. Development runs, if
needed, use 280001 and 280002 only and are excluded. No changing the main rule after
inspecting its results. Record software errors and any departures.

## Histories and costs

One hidden layer of rectified linear units, no bias, 14 inputs. Train two linear outputs
for 256 batches of size 128 by Adam with learning rate 0.01 on mean squared error.
Signed labels are (A,C), (-A,C), (B,C), (x0,x1), (x2,x3), (D,C).
A zero-initialized old output matrix makes sign reversal an exact symmetry check. Include
the untrained initialization, raw inputs and all 91 pair products as controls. No early
stopping. Record old-head accuracy on test styles before discarding that head. The
components determine the rule, but no joint equality label is provided to those histories.
All matched histories have equal numbers of labels and updates. This matches nominal
computation, not subjective difficulty. After this step the feature map stays frozen.

Normalize feature vectors to Euclidean norm at most 1 by dividing by their norm (use 1
if the norm is zero). Append 2 times a color sign as a skip input. Fit a scalar linear
output, no intercept, by minimizing mean squared error plus lambda times squared norm,
lambda = 0.0001. In the common demonstration use all rows with A=B, with color A and
label A. Evaluate with aligned and flipped colors on held-out agreement rows. On conflict
rows erase the color without providing new answers and count agreement with A vs B.
We expect identical hard predictions in the color task, not equal logits or losses.
Vary the color coefficient in a secondary check (0, 0.25, 0.5, 1, 2). Evaluate the sign of
0 as +1. Include raw margins or losses to reveal score saturation.

## Labelled diagnostic

Fit fresh independent readouts for A and B on the same nested prefixes of a random
permutation of the probe pool, budgets n = 4, 16, 64, 256, 1024, 4096 distinct labelled
rows per rule. Include each with both colors, so the optimal color weight is zero.
Score the full held-out factorial. Also report agreement and conflict subsets. Save
sufficient counts to recompute metrics. This diagnostic can teach. Do not insert these
labels into the common demonstration. All conditions are run at every budget. No
per-seed tuning. Compare equal budgets across histories.

## Decision rules fixed before runs

- Primary: consider exposure to A vs B, not the sign of its name. At each n let R(t|h)
  be test accuracy of a newly fitted probe for target t after history h. The symmetric
  advantage is G = (R(A|A)-R(B|A)+R(B|B)-R(A|B))/2. Report G at 16 and 4096
  and their paired difference. A drop of at least 0.20 at width 512 is practically large.
  A smaller or opposite effect weakens the hypothesis. Report seed means and 95%
  percentile intervals from 10000 paired block resamples using seed 15551. Report both
  widths, all budgets and failures regardless of the sign. Intervals are descriptive.
- As a source classifier call A if R(A|h)-R(B|h) >= 0.10, B if <= -0.10 and abstain
  otherwise. Also test an absolute rule 'A was taught' at R(A|h) >= 0.90. Count hits,
  false calls and abstentions on declared histories, including neutral and random
  controls. Parts histories are separate stress tests. The classification target is direct
  prior labels (including the sign reversal as equivalent), not a general cognitive state.
- A complementary no-new-label statistic uses the common head on conflict rows without
  color and compares its A and B accuracies with the same 0.10 margin. Compare with
  discarding that head and buying new labels. An informativeness failure on exposure
  controls or false calls on neutral histories counts against this diagnostic.
- Checks: untrained and pair-product controls estimate what the diagnostic itself can
  learn. Verify disjoint styles, training counts, old accuracy, label symmetry, normal
  equations and equivalence to explicit color doubling. Check the predicted color
  dominance and do not misinterpret equal accuracy as equal probabilities. Preserve all
  per-block results, the generator and a separate analysis. Include no external datasets.
