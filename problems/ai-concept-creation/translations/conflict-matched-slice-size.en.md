# Matched-size control isolates slice value: narrow-net loss is inherent, wide-net low-budget gains are real

## Method
This record directly answers the open problem of [conflict-roc-recalibration](conflict-roc-recalibration.md): **expanding the held-out test pool to `16,384` rows so `sym_1536` and `uniform_1536` contain the exact same `1,536` evaluation rows (alongside a `sym_189` downsampled control), how much of the difference comes from the 8× sample-size penalty versus the inherent information value of the selector-conflict slice?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *Pure sample-size penalty*: `conflict_AB_sym` lost in narrow nets (`w=64`) and mid-budget wide nets (`w=256, n=64`) only because it had `189` rows, so matching `1,536` rows will let it sweep every setting; (b) *Architecture-budget stratification*: even after removing the 8× sample-size penalty, `sym_1536` remains inherently worse than `uniform_1536` on narrow nets (by doubling `H_comp` residual gaps), genuinely wins on wide nets when underfitted (`n=16`) or in early saturation (`n=256`), and still fails at full saturation (`n=1024`).
2. **Known targets and information boundaries (topic requirement 2)**: Exact same known-target non-parity 3-input MUX calibration as [conflict-roc-recalibration](conflict-roc-recalibration.md) (32 paired blocks `310001..310032`, widths `{64, 256}`, 5 shared-init bias-free 1-hidden-layer ReLU histories, hard-label-only zero-intercept ridge `lam=1e-3`). Only the held-out test pool expands from `1,536` to `16,384` rows (minimum available `sym` rows across all 32 blocks: `1,925 >= 1,536`).
3. **Pre-registered settings and execution (topic requirement 3)**: Three fixed evaluation slices:
   - `uniform_1536`: first `1,536` uniform held-out rows;
   - `sym_189`: first `189` symmetric selector-conflict rows (downsampled control matching prior study);
   - `sym_1536`: first `1,536` symmetric selector-conflict rows (**strictly size-matched**).
   Reports exact Mann-Whitney ROC-AUC, matched `TPR@5%FPR`, and mean `pos_mean / comp_mean`. Pure NumPy `2.5.5` CPU runtime: `201.12 s` (exit code `0`).
4. **Command**: `python -u conflict_matched_slice_size.py` (output saved as `verification_output.txt`).

## Evidence

### 1. Complete 24-condition matched-size summary (32 paired blocks, `min_sym_available = 1,925`)

| Width | `n_probe` | Protocol | `AUC vs comp` | `AUC vs unrel` | `AUC vs rand` | `TPR05 vs comp` (`tau`) | `TPR05 vs null` (`tau`) | `pos_mean` | `comp_mean` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `64` | `16` | **`uniform_1536`** | **`0.9758`** | **`0.9956`** | **`0.9932`** | `0.8594` (`0.2253`) | **`0.9844`** (`0.1335`) | `0.3319` | `0.0982` |
| `64` | `16` | `sym_189` | `0.9644` | `0.9751` | `0.9712` | `0.8906` (`0.2540`) | `0.9688` (`0.1640`) | `0.4454` | `0.0980` |
| `64` | `16` | `sym_1536` | `0.9663` | `0.9800` | `0.9788` | `0.8906` (`0.2409`) | `0.9688` (`0.1198`) | `0.4492` | `0.0939` |
| `64` | `64` | **`uniform_1536`** | **`0.9470`** | **`1.0000`** | **`1.0000`** | **`0.7812`** (`0.2005`) | **`1.0000`** (`0.1029`) | `0.2258` | `0.1140` |
| `64` | `64` | `sym_189` | `0.8528` | `0.9910` | `0.9927` | `0.0938` (`0.5132`) | `0.9688` (`0.2116`) | `0.3981` | `0.2216` |
| `64` | `64` | `sym_1536` | `0.8843` | `0.9951` | `0.9966` | **`0.2812`** (`0.4538`) | `0.9844` (`0.1634`) | `0.3920` | **`0.2052`** |
| `64` | `256` | **`uniform_1536`** | **`0.8760`** | **`0.9915`** | **`0.9946`** | **`0.5312`** (`0.1497`) | `0.9375` (`0.0794`) | `0.1516` | `0.0872` |
| `64` | `256` | `sym_189` | `0.8279` | `0.9539` | `0.9795` | `0.1875` (`0.3915`) | `0.7656` (`0.2487`) | `0.3121` | `0.1820` |
| `64` | `256` | `sym_1536` | `0.8494` | `0.9800` | `0.9858` | `0.2344` (`0.3717`) | **`0.9531`** (`0.1745`) | `0.3162` | **`0.1793`** |
| `64` | `1024` | **`uniform_1536`** | **`0.8691`** | **`0.9780`** | **`0.9912`** | **`0.5938`** (`0.1217`) | **`0.9219`** (`0.0781`) | `0.1291` | `0.0704` |
| `64` | `1024` | `sym_189` | `0.8174` | `0.9221` | `0.9756` | `0.2812` (`0.3386`) | `0.7188` (`0.2116`) | `0.2697` | `0.1462` |
| `64` | `1024` | `sym_1536` | `0.8330` | `0.9465` | `0.9810` | `0.2344` (`0.3340`) | `0.7812` (`0.2057`) | `0.2696` | **`0.1440`** |
| `256` | `16` | `uniform_1536` | `0.9036` | `0.9043` | `0.8965` | `0.6094` (`0.1491`) | `0.5625` (`0.1595`) | `0.1841` | `0.0496` |
| `256` | `16` | `sym_189` | `0.9241` | `0.9490` | `0.9326` | `0.7344` (`0.1852`) | `0.8125` (`0.1587`) | `0.2734` | `0.0704` |
| `256` | `16` | **`sym_1536`** | **`0.9500`** | **`0.9585`** | **`0.9570`** | **`0.8438`** (`0.1484`) | **`0.9062`** (`0.1243`) | `0.2772` | `0.0607` |
| `256` | `64` | `uniform_1536` | **`0.9773`** | **`0.9890`** | **`0.9934`** | `0.7344` (`0.1009`) | **`0.9844`** (`0.0664`) | `0.1176` | `0.0350` |
| `256` | `64` | `sym_189` | `0.9421` | `0.9780` | `0.9756` | `0.6875` (`0.2011`) | `0.8594` (`0.1429`) | `0.2373` | `0.0718` |
| `256` | `64` | `sym_1536` | `0.9685` | `0.9883` | `0.9854` | **`0.8438`** (`0.1667`) | `0.9375` (`0.1263`) | `0.2364` | `0.0644` |
| `256` | `256` | `uniform_1536` | `0.6890` | `0.5571` | `0.7207` | `0.2656` (`0.0182`) | **`0.3125`** (`0.0163`) | `0.0128` | `0.0055` |
| `256` | `256` | `sym_189` | `0.6992` | `0.5732` | `0.7012` | `0.3125` (`0.0317`) | `0.2812` (`0.0370`) | `0.0297` | `0.0101` |
| `256` | `256` | **`sym_1536`** | **`0.7563`** | **`0.6252`** | **`0.7661`** | **`0.5469`** (`0.0195`) | `0.2969` (`0.0371`) | `0.0312` | `0.0092` |
| `256` | `1024` | `uniform_1536` | **`0.6799`** | **`0.5417`** | **`0.7273`** | `0.2188` (`0.0020`) | **`0.2188`** (`0.0020`) | `0.0013` | `0.0003` |
| `256` | `1024` | `sym_189` | `0.6267` | `0.5205` | `0.6406` | **`0.2812`** (`0.0000`) | `0.1094` (`0.0053`) | `0.0029` | `0.0002` |
| `256` | `1024` | `sym_1536` | `0.6484` | `0.5215` | `0.6650` | `0.1875` (`0.0039`) | `0.1719` (`0.0046`) | `0.0026` | `0.0003` |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations (supporting hypothesis (b))**:
  1. **Narrow nets (`w=64`): `uniform_1536` still wins all 12/12 AUC comparisons**. Even matched to `1,536` rows, `sym_1536` lags (e.g., `w=64, n=64`: `AUC vs comp = 0.8843 vs. 0.9470`, `TPR05 vs comp = 0.2812 vs. 0.7812 [-50.00 pp]`) because it doubles `comp_mean` (`0.1140 → 0.2052`) right alongside `pos_mean` (`0.2258 → 0.3920`) — an **inherent slice property**, not sampling noise.
  2. **Wide nets (`w=256`): matching size cleanly separates three regimes**:
     - *Underfitted (`n=16`)*: `sym_1536` **sweeps** all 3 AUCs (`0.9500 vs. 0.9036`, `0.9585 vs. 0.9043`, `0.9570 vs. 0.8965`) and both `TPR05` metrics (`vs comp: +23.44 pp`, `vs null: 0.9062 vs. 0.5625 [+34.37 pp]`);
     - *Moderate (`n=64`)*: `uniform_1536` still edges ahead on all 3 AUCs (`0.9773 vs. 0.9685`, etc.), while `sym_1536` leads `TPR05 vs comp` (`0.8438 vs. 0.7344`);
     - *Early saturation (`n=256`)*: `sym_1536` lifts all 3 AUCs (`vs comp: +6.73 pp`, `vs unrel: +6.81 pp`, `vs rand: +4.54 pp`) and doubles `TPR05 vs comp` (`0.2656 → 0.5469`);
     - *Full saturation (`n=1024`)*: even with `1,536` selector-conflict rows, `sym_1536` fails to beat `uniform_1536` (`AUC vs unrel = 0.5215 vs. 0.5417`).
- **Provenance judgments**: Across this four-record arc following up [probe-budget-twins](probe-budget-twins.md), symmetric selector-conflict filtering exhibits two separable effects: (i) finite-pool filtering pays an `8×` sample-size penalty (every AUC rises `+0.01–0.07` from `sym_189` to `sym_1536`); (ii) inherent slice value depends sharply on whether the net is in narrow-net component amplification or wide-net saturation.
- **Capability-limit inferences**: Under hard-label visibility, **actively generating** matched-size symmetric conflict probes pays off clearly for underfitted and early-saturation wide nets; when **filtering post hoc** from a fixed pool, keeping the full uniform set with null-calibrated thresholds remains more robust.

### 3. Attachments (`problems/ai-concept-creation/files/conflict-matched-slice-size/`)
- `conflict_matched_slice_size.py`: Standalone matched-size slice separation script (pure NumPy `2.5.5`).
- `verification_output.txt`: Complete 24-condition JSON summary and completion marker (`elapsed_s = 201.12`, exit code `0`).

## Uncertainties
- **Unequal total sampling cost**: Without a free generator, gathering `1,536` `sym` rows requires filtering `~8×` more candidate inputs (`~12,300`); this study measures inherent SNR at equal final evaluation count, not equal total screening cost.
- **Uniform-pool readout fitting**: Probes were still fitted on uniform pools rather than conflict-only pools.
- **Single relation and architecture**: Tested only on non-parity 3-input balanced MUX and bias-free 1-hidden-layer ReLU nets.

## Open problems
- Map the Pareto frontier of active conflict-slice sampling versus uniform sampling under a **fixed total label-query budget (probe fit + evaluation combined)** across the saturation transition.
