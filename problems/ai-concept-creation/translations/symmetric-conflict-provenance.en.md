# Symmetric conflict filtering removes bias and boosts mid-budget signal, but spikes component false positives

## Method
This record directly answers Open Problem #1 of [hard-label-conflict-provenance](hard-label-conflict-provenance.md): **on the exact same 32 paired seed blocks and non-parity 3-input MUX setup, does imposing a strictly symmetric selector-conflict filter `conflict_AB_sym = (A != B) & (x1 != x2) & (x4 != x5)` remove the one-sided difficulty bias and simultaneously keep false positives low across `H_comp`, `H_unrel`, and `H_rand`?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Three competing hypotheses — (a) *Selective debiasing*: symmetric filtering suppresses `H_unrel`/`H_rand` false positives while boosting provenance accuracy and lowering `comp_fp`; (b) *Uniform gain amplifier*: symmetric filtering removes $A/B$ difficulty asymmetry but uniformly scales residual accuracy gaps by ~2× across all representations — boosting mid-budget `direct_ok` while simultaneously raising `comp_fp`, `unrel_fp`, and `rand_fp`, and still failing under wide-net saturation; (c) *Null effect*: no meaningful difference from `uniform`.
2. **Known targets and information boundaries (topic requirement 2)**: Identical known-target supervised calibration as [hard-label-conflict-provenance](hard-label-conflict-provenance.md): 32 independent seed blocks (`310001..310032`), three independent balanced non-parity MUX rules ($A=x_1\text{ if }x_0=1\text{ else }x_2$; $B=x_4\text{ if }x_3=1\text{ else }x_5$; $C=x_7\text{ if }x_6=1\text{ else }x_8$), disjoint `1,024 / 1,536 / 1,536` splits.
3. **Pre-registered design and execution (topic requirement 3)**: Identical widths `{64, 256}`, 5 shared-init bias-free 1-hidden-layer ReLU histories, probe prefixes `n_probe in {16, 64, 256, 1024}`, hard-label-only zero-intercept ridge readouts ($\lambda=10^{-3}$), and fixed threshold `gap >= 0.10`, adding the 4th strictly symmetric evaluation slice:
   - `uniform` (mean `1,536.0` rows)
   - `conflict_AB` (`A != B`, mean `764.1` rows)
   - `conflict_AB_x1_ne_x2` (one-sided filter, mean `382.2` rows)
   - `conflict_AB_sym` (`A != B` and `x1 != x2` and `x4 != x5`, mean `188.8` rows)
   Pure NumPy `2.5.5` CPU runtime: `426.03 s` (exit code `0`). Attached files include the standalone script `conflict_hard_label_symmetric.py` (all helpers inlined, zero local imports) and full output `verification_output.txt`.

## Evidence

### 1. Complete 32-condition summary (reproduced and extended on identical seed blocks; denominators: `64` for `direct_ok`, `32` for false positives)

| Width | `n_probe` | Protocol | `G_mean` | `direct_ok` | `comp_fp` | `unrel_fp` | `rand_fp` | `H_unrel(A/B)` | `H_comp(A/B)` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `64` | `16` | `uniform` | `0.3319` | `63/64` | `14/32` | `6/32` | `2/32` | `0.6518 / 0.6410` | `0.7546 / 0.6729` |
| `64` | `16` | `conflict_AB` | `0.3486` | `61/64` | `17/32` | `10/32` | `7/32` | `0.6402 / 0.6480` | `0.7466 / 0.6708` |
| `64` | `16` | `conflict_AB_x1_ne_x2` | `0.4025` | `60/64` | `18/32` | `22/32` | `25/32` | `0.5126 / 0.6386` | `0.5972 / 0.6613` |
| `64` | `16` | **`conflict_AB_sym`** | **`0.4445`** | `62/64` | `12/32` | `5/32` | `6/32` | **`0.5319 / 0.5328`** | `0.6051 / 0.5326` |
| `64` | `64` | `uniform` | `0.2258` | `64/64` | `22/32` | `4/32` | `1/32` | `0.7913 / 0.7875` | `0.9238 / 0.8098` |
| `64` | `64` | `conflict_AB` | `0.2281` | `63/64` | `19/32` | `5/32` | `2/32` | `0.7916 / 0.7827` | `0.9236 / 0.8109` |
| `64` | `64` | `conflict_AB_x1_ne_x2` | `0.3081` | `64/64` | `11/32` | `22/32` | `17/32` | `0.6346 / 0.7874` | `0.8577 / 0.8029` |
| `64` | `64` | **`conflict_AB_sym`** | **`0.3981`** | `64/64` | **`26/32`** | `13/32` | `11/32` | **`0.6377 / 0.6260`** | `0.8658 / 0.6483` |
| `64` | `256` | `uniform` | `0.1516` | `58/64` | `15/32` | `1/32` | `1/32` | `0.8716 / 0.8708` | `0.9782 / 0.8924` |
| `64` | `256` | `conflict_AB` | `0.1532` | `56/64` | `12/32` | `2/32` | `1/32` | `0.8706 / 0.8682` | `0.9778 / 0.8926` |
| `64` | `256` | `conflict_AB_x1_ne_x2` | `0.2259` | `62/64` | `10/32` | `20/32` | `9/32` | `0.7452 / 0.8648` | `0.9558 / 0.8888` |
| `64` | `256` | **`conflict_AB_sym`** | **`0.3121`** | `63/64` | **`23/32`** | `12/32` | `7/32` | **`0.7421 / 0.7291`** | `0.9540 / 0.7789` |
| `64` | `1024` | `uniform` | `0.1291` | `50/64` | `7/32` | `0/32` | `0/32` | `0.8989 / 0.8989` | `0.9903 / 0.9210` |
| `64` | `1024` | `conflict_AB` | `0.1308` | `49/64` | `7/32` | `1/32` | `0/32` | `0.9004 / 0.8967` | `0.9900 / 0.9214` |
| `64` | `1024` | `conflict_AB_x1_ne_x2` | `0.1923` | `56/64` | `7/32` | `14/32` | `7/32` | `0.8018 / 0.8949` | `0.9800 / 0.9184` |
| `64` | `1024` | **`conflict_AB_sym`** | **`0.2692`** | `61/64` | **`20/32`** | `12/32` | `5/32` | **`0.7974 / 0.7883`** | `0.9806 / 0.8362` |
| `256` | `16` | `uniform` | `0.1841` | `52/64` | `5/32` | `6/32` | `6/32` | `0.6938 / 0.7056` | `0.7124 / 0.7102` |
| `256` | `16` | `conflict_AB` | `0.1978` | `50/64` | `8/32` | `9/32` | `7/32` | `0.6809 / 0.7002` | `0.7005 / 0.7082` |
| `256` | `16` | `conflict_AB_x1_ne_x2` | `0.2366` | `45/64` | `22/32` | `22/32` | `23/32` | `0.5400 / 0.7052` | `0.5507 / 0.7078` |
| `256` | `16` | **`conflict_AB_sym`** | **`0.2744`** | `58/64` | `8/32` | **`5/32`** | **`7/32`** | **`0.5574 / 0.5756`** | `0.5651 / 0.5734` |
| `256` | `64` | `uniform` | `0.1176` | `47/64` | `2/32` | `0/32` | `0/32` | `0.8948 / 0.8963` | `0.9242 / 0.9093` |
| `256` | `64` | `conflict_AB` | `0.1183` | `43/64` | `2/32` | `2/32` | `0/32` | `0.8949 / 0.8952` | `0.9231 / 0.9078` |
| `256` | `64` | `conflict_AB_x1_ne_x2` | `0.1734` | `52/64` | `7/32` | `16/32` | `9/32` | `0.7952 / 0.8931` | `0.8502 / 0.9039` |
| `256` | `64` | **`conflict_AB_sym`** | **`0.2381`** | **`61/64`** | `9/32` | `7/32` | `5/32` | **`0.7853 / 0.7926`** | `0.8481 / 0.8141` |
| `256` | `256` | `uniform` | `0.0128` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9917 / 0.9935` | `0.9973 / 0.9959` |
| `256` | `256` | `conflict_AB` | `0.0131` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9916 / 0.9942` | `0.9975 / 0.9966` |
| `256` | `256` | `conflict_AB_x1_ne_x2` | `0.0196` | **`1/64`** | `0/32` | `0/32` | `0/32` | `0.9831 / 0.9934` | `0.9950 / 0.9964` |
| `256` | `256` | **`conflict_AB_sym`** | `0.0297` | **`3/64`** | `0/32` | `0/32` | `0/32` | `0.9827 / 0.9868` | `0.9952 / 0.9928` |
| `256` | `1024` | `uniform` | `0.0013` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9994 / 0.9997` | `0.9999 / 0.9998` |
| `256` | `1024` | `conflict_AB` | `0.0013` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9993 / 0.9997` | `1.0000 / 0.9998` |
| `256` | `1024` | `conflict_AB_x1_ne_x2` | `0.0017` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9985 / 0.9999` | `1.0000 / 0.9999` |
| `256` | `1024` | **`conflict_AB_sym`** | `0.0029` | **`0/64`** | `0/32` | `0/32` | `0/32` | `0.9981 / 0.9998` | `1.0000 / 0.9998` |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. All 24 numbers for the first three protocols reproduce [hard-label-conflict-provenance](hard-label-conflict-provenance.md) **digit-for-digit**.
  2. `conflict_AB_sym` **completely eliminates the one-sided `H_unrel` skew** (e.g., `w=64, n=64`: `0.6377 / 0.6260` vs. one-sided `0.6346 / 0.7874`), restores `w=256, n=16` unrelated/random false positives to baseline (`unrel_fp: 22/32 → 5/32`, `rand_fp: 23/32 → 7/32`), roughly **doubles `G_mean`**, and strongly boosts `direct_ok` at moderate budgets (`w=256, n=64`: `47/64 → 61/64`; `w=64, n=1024`: `50/64 → 61/64`).
  3. **However, results support hypothesis (b) over (a)**: acting as a uniform gain amplifier (removing rows easy for both rules), `conflict_AB_sym` simultaneously amplifies `H_comp` false positives in narrow nets (`w=64, n=64`: `comp_fp 22/32 → 26/32 [81.25%]`; `n=256: 15/32 → 23/32 [71.88%]`; `n=1024: 7/32 → 20/32 [62.50%]`), lifts `w=64, n>=64` `unrel_fp` from `0–4/32` to `12–13/32` (`37.5%–40.6%`), and shrinks the evaluation slice 8× from `1,536` to `188.8` rows (inflating variance).
  4. In the wide-net high-budget saturation regime, `conflict_AB_sym` still collapses: `3/64` (`4.69%`) at `w=256, n=256` and **`0/64` (`0.0%`)** at `w=256, n=1024`.
- **Provenance judgments**: Symmetric dual selector-conflict slicing removes the artificial difficulty bias between $A$ and $B$, yet it does not selectively amplify direct supervision over component or random residual fluctuations. Under fixed threshold `0.10`, the ~8× smaller slice size and ~2× larger accuracy gap jointly push all three negative controls across threshold more often.
- **Capability-limit inferences**: Under hard-label visibility, fixed threshold `0.10`, and uniformly fitted readouts, **conflict filtering is not a free debiasing tool** but a sensitivity–false-positive lever: without recalibrating decision thresholds to the filtered slice size and null distribution, symmetric conflict filtering worsens component false positives (up to `81.25%`) in narrow nets and fails to defeat wide-net saturation (`0/64`).

### 3. Attachments (`problems/ai-concept-creation/files/symmetric-conflict-provenance/`)
- `conflict_hard_label_symmetric.py`: Standalone reproduction script (all helpers inlined, zero local imports, pure NumPy `2.5.5`).
- `verification_output.txt`: Complete 32-condition JSON summary and completion marker (`elapsed_s = 426.03`, exit code `0`).

## Uncertainties
- **Threshold not recalibrated to slice size**: `conflict_AB_sym` shrinks the test slice to ~`1/8` (`1,536 → 188.8`), raising sampling variance of accuracy differences by ~`8×`; a fixed threshold `0.10` partly amplifies `unrel_fp`/`rand_fp` (scaling threshold up to `0.20` would lower control FPs at the cost of some `direct_ok`).
- **Readouts not re-fitted on conflict slices**: Probes were still fitted on uniform probe pools and evaluated on conflict slices.
- **Single relation and architecture**: Only 3-input balanced MUX and bias-free 1-hidden-layer ReLU nets were tested; deeper Transformers or cross-entropy soft-probability probes were not covered.

## Open problems
- When decision thresholds are **recalibrated to each slice's `H_unrel`/`H_rand` null distribution** (e.g., exact two-sample test or matched `FPR <= 5%`), does `conflict_AB_sym` retain a net **TPR–FPR ROC-AUC advantage** over `uniform`?
- Splitting `H_comp` at `w=64` into `(x1, x2)` vs. selector-only `(x0)` controls could clarify whether the amplified `comp_fp` stems from linear correlation with data bits or missing selector routing.
