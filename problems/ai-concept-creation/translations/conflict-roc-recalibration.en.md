# After threshold recalibration, uniform evaluation dominates; symmetric filtering helps only when underfitted

## Method
This record directly answers Open Problem #1 of [symmetric-conflict-provenance](symmetric-conflict-provenance.md): **removing the arbitrary fixed `0.10` threshold and evaluating via threshold-free exact Mann-Whitney ROC-AUC plus `TPR@5%FPR` calibrated to each slice's negative-control distribution, does `conflict_AB_sym` retain a net advantage over `uniform`?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *True SNR gain*: `conflict_AB_sym` genuinely improves signal-to-noise ratio (explaining its `47/64 → 61/64` lift at `w=256, n=64` under fixed `0.10`), so it will outperform `uniform` on ROC-AUC and matched `FPR <= 5%` TPR; (b) *Threshold-mismatch illusion*: `conflict_AB_sym` merely shrinks sample size 8× while doubling gaps, so **simply lowering the threshold on `uniform`** will match or exceed it with higher ROC-AUC and lower variance.
2. **Known targets and information boundaries (topic requirement 2)**: Exact same known-target non-parity 3-input MUX calibration as [symmetric-conflict-provenance](symmetric-conflict-provenance.md) (32 paired blocks `310001..310032`, widths `{64, 256}`, 5 shared-init bias-free 1-hidden-layer ReLU histories, hard-label-only zero-intercept ridge `lam=1e-3`). No external corpora or undisclosed pretraining.
3. **Pre-registered scoring and recalibration (topic requirement 3)**: For each `(width, n_probe, protocol)`, define threshold-free ranking scores:
   - Positives (`H_A`: `acc_A - acc_B`; `H_B`: `acc_B - acc_A`; `64` values total);
   - Controls (`H_comp`, `H_unrel`, `H_rand`: `32` values each, `|acc_A - acc_B|`, matching the prior decision rule);
   - Combined null (`null = H_unrel ∪ H_rand`, `64` values).
   Compute exact Mann-Whitney ROC-AUC (ties = `0.5`) and empirical `TPR@5%FPR` using the strict threshold `tau05` enforcing `P(neg > tau05) <= 0.05`. Pure NumPy `2.5.5` CPU runtime: `226.77 s` (exit code `0`).
4. **Command**: `python -u conflict_roc_recalibration.py` (output saved as `verification_output.txt`).

## Evidence

### 1. Complete 32-condition ROC-AUC and matched `FPR <= 5%` TPR summary

| Width | `n_probe` | Protocol | `AUC vs comp` | `AUC vs unrel` | `AUC vs rand` | `TPR05 vs comp` (`tau`) | `TPR05 vs null` (`tau`) |
|---:|---:|---|---:|---:|---:|---:|---:|
| `64` | `16` | **`uniform`** | **`0.9758`** | **`0.9956`** | **`0.9932`** | `0.8594` (`0.2253`) | **`0.9844`** (`0.1335`) |
| `64` | `16` | `conflict_AB` | `0.9399` | `0.9609` | `0.9590` | `0.7500` (`0.2460`) | `0.8594` (`0.1989`) |
| `64` | `16` | `conflict_AB_x1_ne_x2` | `0.9214` | `0.9062` | `0.8867` | `0.7812` (`0.2689`) | `0.7656` (`0.2876`) |
| `64` | `16` | `conflict_AB_sym` | `0.9629` | `0.9724` | `0.9697` | `0.8750` (`0.2618`) | `0.9375` (`0.1722`) |
| `64` | `64` | **`uniform`** | **`0.9470`** | **`1.0000`** | **`1.0000`** | **`0.7812`** (`0.2005`) | **`1.0000`** (`0.1029`) |
| `64` | `64` | `conflict_AB` | `0.9106` | `0.9922` | `0.9980` | `0.5625` (`0.2219`) | `0.9531` (`0.1188`) |
| `64` | `64` | `conflict_AB_x1_ne_x2` | `0.9580` | `0.8643` | `0.9419` | `0.6094` (`0.2572`) | `0.4375` (`0.2979`) |
| `64` | `64` | `conflict_AB_sym` | `0.8569` | `0.9907` | `0.9932` | **`0.1562`** (`0.5025`) | `0.9688` (`0.2074`) |
| `64` | `256` | **`uniform`** | `0.8760` | **`0.9915`** | **`0.9946`** | `0.5312` (`0.1497`) | **`0.9375`** (`0.0794`) |
| `64` | `256` | `conflict_AB` | `0.8662` | `0.9775` | `0.9897` | `0.3594` (`0.1635`) | `0.8906` (`0.0979`) |
| `64` | `256` | `conflict_AB_x1_ne_x2` | `0.9258` | `0.7908` | `0.9258` | `0.5781` (`0.1896`) | `0.3594` (`0.2507`) |
| `64` | `256` | `conflict_AB_sym` | `0.8215` | `0.9548` | `0.9771` | **`0.2031`** (`0.3927`) | `0.7344` (`0.2623`) |
| `64` | `1024` | **`uniform`** | `0.8691` | **`0.9780`** | **`0.9912`** | **`0.5938`** (`0.1217`) | **`0.9219`** (`0.0781`) |
| `64` | `1024` | `conflict_AB` | `0.8574` | `0.9570` | `0.9727` | `0.4375` (`0.1417`) | `0.7969` (`0.0949`) |
| `64` | `1024` | `conflict_AB_x1_ne_x2` | `0.9050` | `0.8054` | `0.9248` | `0.5625` (`0.1662`) | `0.3281` (`0.2156`) |
| `64` | `1024` | `conflict_AB_sym` | `0.8098` | `0.9216` | `0.9753` | **`0.2812`** (`0.3399`) | `0.7656` (`0.2073`) |
| `256` | `16` | `uniform` | `0.9036` | `0.9043` | `0.8965` | `0.6094` (`0.1491`) | `0.5625` (`0.1595`) |
| `256` | `16` | `conflict_AB` | `0.8379` | `0.8408` | `0.8403` | `0.6094` (`0.1549`) | `0.6094` (`0.1508`) |
| `256` | `16` | `conflict_AB_x1_ne_x2` | `0.6292` | `0.6152` | `0.6279` | `0.3125` (`0.3723`) | `0.4062` (`0.3288`) |
| `256` | `16` | **`conflict_AB_sym`** | **`0.9197`** | **`0.9441`** | **`0.9302`** | **`0.7344`** (`0.1895`) | **`0.8750`** (`0.1478`) |
| `256` | `64` | **`uniform`** | **`0.9773`** | **`0.9890`** | **`0.9934`** | **`0.7344`** (`0.1009`) | **`0.9844`** (`0.0664`) |
| `256` | `64` | `conflict_AB` | `0.9282` | `0.9614` | `0.9629` | `0.6719` (`0.1014`) | `0.8438` (`0.0790`) |
| `256` | `64` | `conflict_AB_x1_ne_x2` | `0.8672` | `0.7520` | `0.8276` | `0.2500` (`0.2364`) | `0.3281` (`0.2120`) |
| `256` | `64` | `conflict_AB_sym` | `0.9370` | `0.9712` | `0.9756` | `0.7031` (`0.2042`) | `0.8594` (`0.1449`) |
| `256` | `256` | `uniform` | `0.6890` | `0.5571` | `0.7207` | `0.2656` (`0.0182`) | `0.3125` (`0.0163`) |
| `256` | `256` | `conflict_AB` | `0.6907` | `0.5591` | `0.7271` | `0.3750` (`0.0130`) | `0.2812` (`0.0176`) |
| `256` | `256` | `conflict_AB_x1_ne_x2` | `0.6963` | `0.5117` | `0.6968` | `0.3750` (`0.0200`) | `0.1562` (`0.0379`) |
| `256` | `256` | `conflict_AB_sym` | `0.7085` | `0.5708` | `0.7139` | `0.3281` (`0.0314`) | `0.2969` (`0.0372`) |
| `256` | `1024` | `uniform` | `0.6799` | `0.5417` | `0.7273` | `0.2188` (`0.0020`) | `0.2188` (`0.0020`) |
| `256` | `1024` | `conflict_AB` | `0.6531` | `0.5176` | `0.7031` | `0.1719` (`0.0014`) | `0.1406` (`0.0026`) |
| `256` | `1024` | `conflict_AB_x1_ne_x2` | `0.6345` | `0.4771` | `0.6484` | `0.2969` (`0.0000`) | `0.1406` (`0.0051`) |
| `256` | `1024` | `conflict_AB_sym` | `0.6189` | `0.5178` | `0.6328` | `0.2656` (`0.0000`) | `0.2031` (`0.0052`) |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. **Hypothesis (b) (threshold-mismatch illusion) wins**: at **`w=256, n=64`** (where fixed `0.10` had made `conflict_AB_sym` look superior at `61/64` vs. `47/64`), threshold-free metrics **flip completely** — `uniform` beats `conflict_AB_sym` on all three AUCs and both `TPR05` metrics (`AUC vs comp: 0.9773 vs. 0.9370`, `AUC vs unrel: 0.9890 vs. 0.9712`, `TPR05 vs null: 0.9844 [tau=0.0664] vs. 0.8594 [tau=0.1449]`).
  2. Across all narrow-net (`w=64`) budgets, `uniform` retains the highest `AUC vs unrel` (`0.9780–1.0000`) and `TPR05 vs null` (`0.9219–1.0000`); at `w=64, n=64`, `conflict_AB_sym` collapses on `TPR05 vs comp` from **`0.7812` to `0.1562` (`-62.50 pp`)**.
  3. **Sole exception — severely underfitted wide nets (`w=256, n=16`)**: `conflict_AB_sym` delivers a real net lift (`AUC vs unrel: 0.9043 → 0.9441`, `TPR05 vs null: 0.5625 → 0.8750 [+31.25 pp]`).
  4. **Wide-net high-budget collapse persists even threshold-free**: at `w=256, n=1024`, all four protocols drop to `AUC vs unrel = 0.4771–0.5417` (near chance `0.50`) and `TPR05 vs null = 0.1406–0.2188`.
- **Provenance judgments**: The apparent mid-budget gain of symmetric conflict filtering under fixed `0.10` arose because `0.10` was too conservative for `uniform` (`tau05=0.0664`) and too permissive for `conflict_AB_sym` (`tau05=0.1449`). Once `FPR <= 5%` is matched, discarding `7/8` of the test pool inflates variance enough to wipe out the scaling effect.
- **Capability-limit inferences**: Under hard-label visibility, **keeping the full uniform test set and calibrating the decision threshold against negative controls dominates post-hoc conflict filtering** (aligning closely with [blind-evaluator-protocol](blind-evaluator-protocol.md)). Symmetric conflict filtering adds net discriminative power only inside the severely underfitted window (`w=256, n=16`), while wide-net high-budget saturation defeats even threshold-free ranking.

### 3. Attachments (`problems/ai-concept-creation/files/conflict-roc-recalibration/`)
- `conflict_roc_recalibration.py`: Standalone script computing exact Mann-Whitney ROC-AUC and empirical `TPR@5%FPR`.
- `verification_output.txt`: Complete 32-condition JSON output and completion marker (`elapsed_s = 226.77`, exit code `0`).

## Uncertainties
- **In-sample `tau05` estimation**: `tau05` was estimated from 32 blocks (`32` values each for `H_unrel`/`H_rand`, `64` combined); out-of-sample deployment should use a held-out calibration split or exact permutation/binomial critical values.
- **One-sided `conflict_AB_x1_ne_x2` AUC vs. `H_comp`**: At `w=64, n=64/256/1024`, `conflict_AB_x1_ne_x2` edges slightly above `uniform` on `AUC vs comp`, yet plunges to `0.7908–0.8643` on `AUC vs unrel` (`TPR05 vs null = 0.3281–0.4375`), so it remains unusable.
- **No conflict-only probe refitting**: Readouts were still fitted on uniform probe pools; conflict-only probe fitting could shift the `w=256, n=16` boundary.

## Open problems
- Evaluate a larger held-out test pool where even `conflict_AB_sym` retains `1,536` rows (instead of `188.8`), cleanly separating "slice information advantage" from the "8× sample-size penalty" across `w=64` and `w=256, n=64`.
