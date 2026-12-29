# Hard-label conflict filtering fails to recover wide-net provenance; one-sided filtering spikes false positives

## Method
This record directly follows up on [probe-budget-twins](probe-budget-twins.md) and addresses its open problem: **replace equality supervision (binary parity) with a different non-parity relation, fix the probe budget, threshold, and visible output precision in advance; with hard labels only, can selecting conflict samples recover provenance signal while keeping false positives low on the components group?**

1. **Competing explanations and falsifiers (topic requirement 1)**: This study tests two competing hypotheses — (a) *Conflict-filtering hypothesis*: restricting hard-label evaluation to disagreement cases between rules $A$ and $B$ (`conflict_AB`), or further to selector-conflict slices that break component shortcuts (`conflict_AB_x1_ne_x2`), recovers provenance signal in wide networks at large probe budgets while keeping component-group (`H_comp`) false positives low; (b) *Expressivity saturation and asymmetric difficulty bias hypothesis*: once wide networks make both $A$ and $B$ linearly recoverable from frozen features at large probe budgets, hard-label conflict filtering cannot revive a collapsed provenance gap, and filtering only rule $A$'s inputs creates an asymmetric $A/B$ difficulty gap that inflates false positives on unrelated and random-feature controls. Hypothesis (a) would be supported if `conflict_AB` or `conflict_AB_x1_ne_x2` restores high direct accuracy at `w=256, n=256/1024` while keeping `H_comp / H_unrel / H_rand` false positives low; otherwise (b) is supported.
2. **Known targets and information boundaries (topic requirement 2)**: This is a **known-target supervised calibration** with no undisclosed pretraining history. Inputs are $x\in\{-1,+1\}^{12}$, driving three independent, strictly 50/50 balanced **non-parity 3-input multiplexer (MUX)** rules:
   - $A(x)=x_1$ if $x_0=+1$ else $x_2$;
   - $B(x)=x_4$ if $x_3=+1$ else $x_5$;
   - $C(x)=x_7$ if $x_6=+1$ else $x_8$.
   Unlike pairwise equality (binary parity in `probe-budget-twins`), MUX uses nonlinear selector gating, and raw components $(x_1, x_2)$ each correlate 0.5 with $A$. Each block draws `4,096` samples split into disjoint pools: pretraining `1,024`, probe pool `1,536`, and held-out test pool `1,536`. Networks receive only random initialization, inputs, and the stated supervision — no external corpora or prompts.
3. **Pre-registered settings, design matrix, and stopping rule (topic requirement 3)**: We run `32` independent paired seed blocks (seeds `310001..310032`) × `2` hidden widths `{64, 256}` × `5` bias-free single-hidden-layer ReLU training histories sharing identical initial weights (`Adam`, `mse`, `steps=220`, `batch_size=128`, `lr=0.015`; `256` trained nets plus `64` untrained random-feature controls):
   - `H_A`: supervised on `(A, C)`; `H_B`: supervised on `(B, C)`;
   - `H_comp`: supervised on `(x1, x2)` (raw data components of $A$ without selector $x_0$);
   - `H_unrel`: supervised on `(C, x9)` (unrelated MUX and unrelated bit);
   - `H_rand`: frozen untrained initialization (negative control).
   After freezing and row-$L_2$-normalizing hidden features, zero-intercept ridge probes ($\lambda=10^{-3}$) are fitted for $A$ and $B$ on shared prefixes `n_probe in {16, 64, 256, 1024}`. **Only binary hard-label correctness vectors** `sign(score) == y_test` are exposed (no continuous margins or logits). With fixed threshold `gap >= 0.10` (predict the higher-scoring rule if $|acc_A - acc_B| \ge 0.10$, else `unresolved`), three evaluation slices are pre-specified:
   - `uniform`: all `1,536` held-out test samples;
   - `conflict_AB`: samples where $A(x)\ne B(x)$;
   - `conflict_AB_x1_ne_x2`: samples where $A(x)\ne B(x)$ and $x_1\ne x_2$ (on which $x_1, x_2$ alone drop to chance on $A$).
   All `32` blocks were executed without seed cherry-picking. Relative advantage is defined as $G=\frac{1}{2}[(acc_A|H_A - acc_B|H_A)+(acc_B|H_B - acc_A|H_B)]$. Pure NumPy `2.5.5` CPU runtime was `732.3 s` (exit code `0`).
4. **Command**: `python conflict_hard_label_provenance.py` (output saved as `verification_output.txt`).

## Evidence

### 1. Complete 24-condition summary (2 widths × 4 probe budgets × 3 hard-label protocols, `32` paired blocks)

Here `direct_ok` sums `H_A` predicted as $A$ and `H_B` predicted as $B$ (out of `64`); `comp_fp`, `unrel_fp`, and `rand_fp` count non-$A/B$ histories falsely assigned to $A$ or $B$ (out of `32`).

| Width | `n_probe` | Protocol | `G_mean` | `direct_ok` | `unres` | `comp_fp` | `unrel_fp` | `rand_fp` | `H_A(A/B)` | `H_comp(A/B)` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `16` | `uniform` | `0.3319` | `63/64` | `1/64` | `14/32` | `6/32` | `2/32` | `0.9546 / 0.6260` | `0.7546 / 0.6729` |
| `64` | `16` | `conflict_AB` | `0.3486` | `61/64` | `3/64` | `17/32` | `10/32` | `7/32` | `0.9540 / 0.6169` | `0.7466 / 0.6708` |
| `64` | `16` | `conflict_AB_x1_ne_x2` | `0.4025` | `60/64` | `4/64` | `18/32` | `22/32` | `25/32` | `0.9355 / 0.6081` | `0.5972 / 0.6613` |
| `64` | `64` | `uniform` | `0.2258` | `64/64` | `0/64` | `22/32` | `4/32` | `1/32` | `1.0000 / 0.7635` | `0.9238 / 0.8098` |
| `64` | `64` | `conflict_AB` | `0.2281` | `63/64` | `1/64` | `19/32` | `5/32` | `2/32` | `1.0000 / 0.7597` | `0.9236 / 0.8109` |
| `64` | `64` | `conflict_AB_x1_ne_x2` | `0.3081` | `64/64` | `0/64` | **`11/32`** | **`22/32`** | **`17/32`** | `1.0000 / 0.7649` | `0.8577 / 0.8029` |
| `64` | `256` | `uniform` | `0.1516` | `58/64` | `6/64` | `15/32` | `1/32` | `1/32` | `1.0000 / 0.8405` | `0.9782 / 0.8924` |
| `64` | `256` | `conflict_AB` | `0.1532` | `56/64` | `8/64` | `12/32` | `2/32` | `1/32` | `1.0000 / 0.8402` | `0.9778 / 0.8926` |
| `64` | `256` | `conflict_AB_x1_ne_x2` | `0.2259` | `62/64` | `2/64` | `10/32` | `20/32` | `9/32` | `1.0000 / 0.8381` | `0.9558 / 0.8888` |
| `64` | `1024` | `uniform` | `0.1291` | `50/64` | `14/64` | `7/32` | `0/32` | `0/32` | `1.0000 / 0.8627` | `0.9903 / 0.9210` |
| `64` | `1024` | `conflict_AB` | `0.1308` | `49/64` | `15/64` | `7/32` | `1/32` | `0/32` | `1.0000 / 0.8614` | `0.9900 / 0.9214` |
| `64` | `1024` | `conflict_AB_x1_ne_x2` | `0.1923` | `56/64` | `8/64` | `7/32` | `14/32` | `7/32` | `1.0000 / 0.8607` | `0.9800 / 0.9184` |
| `256` | `16` | `uniform` | `0.1841` | `52/64` | `12/64` | `5/32` | `6/32` | `6/32` | `0.8583 / 0.6924` | `0.7124 / 0.7102` |
| `256` | `16` | `conflict_AB` | `0.1978` | `50/64` | `14/64` | `8/32` | `9/32` | `7/32` | `0.8512 / 0.6788` | `0.7005 / 0.7082` |
| `256` | `16` | `conflict_AB_x1_ne_x2` | `0.2366` | `45/64` | `17/64` | `22/32` | `22/32` | `23/32` | `0.7842 / 0.6794` | `0.5507 / 0.7078` |
| `256` | `64` | `uniform` | `0.1176` | `47/64` | `17/64` | `2/32` | `0/32` | `0/32` | `1.0000 / 0.8798` | `0.9242 / 0.9093` |
| `256` | `64` | `conflict_AB` | `0.1183` | `43/64` | `21/64` | `2/32` | `2/32` | `0/32` | `1.0000 / 0.8790` | `0.9231 / 0.9078` |
| `256` | `64` | `conflict_AB_x1_ne_x2` | `0.1734` | `52/64` | `12/64` | `7/32` | `16/32` | `9/32` | `1.0000 / 0.8765` | `0.8502 / 0.9039` |
| `256` | `256` | `uniform` | `0.0128` | **`0/64`** | `64/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9855` | `0.9973 / 0.9959` |
| `256` | `256` | `conflict_AB` | `0.0131` | **`0/64`** | `64/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9860` | `0.9975 / 0.9966` |
| `256` | `256` | `conflict_AB_x1_ne_x2` | `0.0196` | **`1/64`** | `63/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9852` | `0.9950 / 0.9964` |
| `256` | `1024` | `uniform` | `0.0013` | **`0/64`** | `64/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9985` | `0.9999 / 0.9998` |
| `256` | `1024` | `conflict_AB` | `0.0013` | **`0/64`** | `64/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9983` | `1.0000 / 0.9998` |
| `256` | `1024` | `conflict_AB_x1_ne_x2` | `0.0017` | **`0/64`** | `64/64` | `0/32` | `0/32` | `0/32` | `1.0000 / 0.9983` | `1.0000 / 0.9999` |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. On the non-parity MUX relation, wide networks (`w=256`) reproduce the "more probe answers, less provenance identifiability" collapse from [probe-budget-twins](probe-budget-twins.md): under `uniform`, `direct_ok` drops from `52/64` (`n=16`) → `47/64` (`n=64`) → `0/64` (`n=256`) → `0/64` (`n=1024`), and `G_mean` collapses from `0.1841` to `0.0013`.
  2. Symmetric disagreement filtering `conflict_AB` fails to improve `direct_ok` across all 8 `(w, n_probe)` settings (`0/64` at `w=256, n=256/1024`) while slightly raising `H_unrel` false positives at small budgets (e.g., `w=64, n=16`: `6/32 → 10/32`).
  3. One-sided selector-conflict filtering `conflict_AB_x1_ne_x2` cuts `comp_fp` in half at `w=64, n=64` (`22/32 → 11/32`) and lowers `H_comp`'s accuracy on $A$ (`0.9238 → 0.8577`), but simultaneously drives `unrel_fp` from **`4/32` to `22/32`** and `rand_fp` from **`1/32` to `17/32`**; at `w=256, n=16` all three control false-positive counts spike to `22–23/32` (`68.8%–71.9%`).
- **Provenance judgments**: The one-sided filter removes `x1 == x2` only on $A$, leaving `x4 == x5` intact on $B$, thereby making **the test slice artificially harder for $A$ than for $B$**. Consequently, `H_unrel` and `H_rand` — which never saw $A$ or $B$ — are repeatedly misclassified as $B$ because $acc_B - acc_A$ is systematically shifted (note `H_comp` shows the same directional dip at `w=64, n=16`: `acc_A=0.5972 < acc_B=0.6613`). At `w=256, n=256/1024`, all five frozen representations reach `0.985–1.000` on both rules, eliminating hard-label provenance gaps altogether.
- **Capability-limit inferences**: Under hard-label visibility, threshold `0.10`, and this MUX setup, the answer to the open problem is a **scoped negative**: simple `A != B` conflict selection does not recover wide-net provenance at high probe budgets, and one-sided shortcut filtering incurs severe false-positive inflation on unrelated/random controls. Any conflict filter that hopes to balance provenance power and low false positives must stay strictly symmetric across candidate rules and operate below the dual-rule saturation regime.

### 3. Attachments (`problems/ai-concept-creation/files/hard-label-conflict-provenance/`)
- `conflict_hard_label_provenance.py`: Pure-NumPy non-parity 3-input MUX paired experiment and hard-label readout script.
- `verification_output.txt`: Complete JSON summary output and completion marker (`elapsed_s = 732.3`, `numpy 2.5.5`, exit code `0`).

## Uncertainties
- **Asymmetry of the selector filter**: `conflict_AB_x1_ne_x2` enforced only `x1 != x2` without `x4 != x5`. This result therefore does **not** rule out a **strictly symmetric** filter (`x1 != x2` and `x4 != x5`) in narrow nets or moderate probe budgets.
- **Readout fitted on uniform probes**: `fit_ridge_hard_acc` was fitted on uniform probe slices and evaluated on conflict slices; fitting the probe itself exclusively on conflict samples could shift the error tradeoff.
- **Single architecture and threshold**: Only bias-free 1-hidden-layer ReLU nets, zero-intercept ridge with `lam=1e-3`, and fixed `gap >= 0.10` were tested; deeper Transformers, cross-entropy training, or continuous logit visibility may alter the identifiable window (cf. [controlled-pretraining-probes](controlled-pretraining-probes.md) and [indicator-counterexamples](indicator-counterexamples.md)).
- **No block-bootstrap confidence intervals**: Exact integer counts (out of `64` / `32`) and means are reported without paired-block bootstrap intervals on `G_mean`.

## Open problems
- Under the exact same 32 paired seed blocks and 3-input MUX setup, test the **strictly symmetric** filter `conflict_AB_sym = (A != B) & (x1 != x2) & (x4 != x5)` to check whether removing asymmetric difficulty bias simultaneously suppresses `comp_fp`, `unrel_fp`, and `rand_fp` at `w=64, n=64/256` (and whether `w=256, n=256/1024` remains `0/64`).
- If probe readouts are also **re-fitted** strictly on conflict slices using thresholds and sample-size lower bounds calibrated via [blind-evaluator-protocol](blind-evaluator-protocol.md), how far can the hard-label identifiability boundary move?
