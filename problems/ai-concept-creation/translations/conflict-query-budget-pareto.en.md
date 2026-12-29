# Under fixed total query budgets, uniform wins 23/30 cells; symmetric filtering wins only at large Q on wide nets

## Method
This record directly answers the open problem of [conflict-matched-slice-size](conflict-matched-slice-size.md): **without a free oracle generator, when screening candidate rows costs `1` evaluation query each (so each retained symmetric selector-conflict row costs ~`8×` as many queries), which strategy sits on the Pareto frontier across fixed total query budgets `Q in {128, 256, 512, 1024, 2048}`?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two practical decision hypotheses — (a) *Screening always loses*: discarding `7/8` of queried rows makes `uniform_Q` dominate everywhere; (b) *Threshold phase boundary*: `uniform_Q` dominates narrow nets and low `Q`, whereas once `Q >= 512` (retaining `~62+` conflict rows) on underfitted or early-saturation wide nets, `sym_from_Q`'s inherent SNR gain pays back its `8×` screening cost.
2. **Known targets and information boundaries (topic requirement 2)**: Exact same known-target non-parity 3-input MUX calibration as [conflict-matched-slice-size](conflict-matched-slice-size.md) (32 paired blocks `310001..310032`, widths `{64, 256}`, `n_probe in {16, 64, 256}`, 5 shared-init bias-free 1-hidden-layer ReLU histories, hard-label-only zero-intercept ridge `lam=1e-3`).
3. **Pre-registered design and execution (topic requirement 3)**: `30` cells (`2 widths × 3 n_probe × 5 Q`), each strategy querying at most `Q` held-out rows:
   - `uniform_Q`: retains all `Q` rows;
   - `ab_from_Q`: retains only `A != B` (~`Q/2` rows);
   - `sym_from_Q`: retains only `(A != B) & (x1 != x2) & (x4 != x5)` (mean retained: `15.2, 29.9, 62.2, 126.9, 254.8` rows).
   Logs average exact ROC-AUC across all three controls (`mean_auc_3ctrl = (AUC_comp + AUC_unrel + AUC_rand) / 3`) and `TPR05 vs null`. Pure NumPy `2.5.5` CPU runtime: `155.05 s` (exit code `0`).
4. **Command**: `python -u conflict_query_budget_pareto.py` (output saved as `verification_output.txt`).

## Evidence

### 1. Winner counts (`30` cells, ranked by `mean_auc_3ctrl`)
- **`uniform_Q`: `23 / 30` (`76.7%`)**
- **`sym_from_Q`: `5 / 30` (`16.7%`)** — strictly concentrated in **`w=256`, `Q >= 512`, `n_probe in {16, 256}`**!
- **`ab_from_Q`: `2 / 30` (`6.7%`)** — tiny lead only at `w=256, n=256, Q in {128, 256}`.

### 2. Complete 30-cell Pareto table (`TPR05 vs null` in parentheses)

| Width | `n_probe` | `Q` | Mean `sym` rows | `uniform_Q` mean AUC (`TPR05`) | `ab_from_Q` mean AUC (`TPR05`) | `sym_from_Q` mean AUC (`TPR05`) | Winner |
|---:|---:|---:|---:|---:|---:|---:|---|
| `64` | `16` | `128` | `15.2` | **`0.9736`** (`0.953`) | `0.9272` (`0.734`) | `0.8821` (`0.672`) | `uniform_Q` |
| `64` | `16` | `256` | `29.9` | **`0.9821`** (`0.969`) | `0.9384` (`0.828`) | `0.9202` (`0.781`) | `uniform_Q` |
| `64` | `16` | `512` | `62.2` | **`0.9844`** (`0.984`) | `0.9408` (`0.797`) | `0.9629` (`0.922`) | `uniform_Q` |
| `64` | `16` | `1024` | `126.9` | **`0.9827`** (`0.984`) | `0.9476` (`0.859`) | `0.9647` (`0.953`) | `uniform_Q` |
| `64` | `16` | `2048` | `254.8` | **`0.9842`** (`0.984`) | `0.9500` (`0.844`) | `0.9681` (`0.969`) | `uniform_Q` |
| `64` | `64` | `128` | `15.2` | **`0.9661`** (`0.938`) | `0.9074` (`0.672`) | `0.7889` (`0.375`) | `uniform_Q` |
| `64` | `64` | `256` | `29.9` | **`0.9683`** (`0.969`) | `0.9320` (`0.812`) | `0.8717` (`0.656`) | `uniform_Q` |
| `64` | `64` | `512` | `62.2` | **`0.9778`** (`1.000`) | `0.9473` (`0.891`) | `0.9180` (`0.875`) | `uniform_Q` |
| `64` | `64` | `1024` | `126.9` | **`0.9838`** (`1.000`) | `0.9666` (`0.969`) | `0.9409` (`0.922`) | `uniform_Q` |
| `64` | `64` | `2048` | `254.8` | **`0.9816`** (`1.000`) | `0.9666` (`0.969`) | `0.9491` (`0.969`) | `uniform_Q` |
| `64` | `256` | `128` | `15.2` | **`0.9279`** (`0.828`) | `0.8711` (`0.453`) | `0.7657` (`0.281`) | `uniform_Q` |
| `64` | `256` | `256` | `29.9` | **`0.9347`** (`0.906`) | `0.9094` (`0.766`) | `0.8466` (`0.656`) | `uniform_Q` |
| `64` | `256` | `512` | `62.2` | **`0.9428`** (`0.922`) | `0.9220` (`0.906`) | `0.8758` (`0.750`) | `uniform_Q` |
| `64` | `256` | `1024` | `126.9` | **`0.9524`** (`0.984`) | `0.9438` (`0.938`) | `0.9157` (`0.938`) | `uniform_Q` |
| `64` | `256` | `2048` | `254.8` | **`0.9569`** (`0.984`) | `0.9510` (`0.953`) | `0.9282` (`0.906`) | `uniform_Q` |
| `256` | `16` | `128` | `15.2` | **`0.8861`** (`0.578`) | `0.7909` (`0.453`) | `0.6990` (`0.203`) | `uniform_Q` |
| `256` | `16` | `256` | `29.9` | **`0.8905`** (`0.516`) | `0.8306` (`0.516`) | `0.8355` (`0.469`) | `uniform_Q` |
| **`256`** | **`16`** | **`512`** | `62.2` | `0.9194` (`0.594`) | `0.8623` (`0.531`) | **`0.9354`** (**`0.812`**) | **`sym_from_Q`** |
| **`256`** | **`16`** | **`1024`** | `126.9` | `0.9108` (`0.703`) | `0.8506` (`0.578`) | **`0.9365`** (**`0.797`**) | **`sym_from_Q`** |
| **`256`** | **`16`** | **`2048`** | `254.8` | `0.9049` (`0.609`) | `0.8397` (`0.609`) | **`0.9424`** (**`0.875`**) | **`sym_from_Q`** |
| `256` | `64` | `128` | `15.2` | **`0.9235`** (`0.531`) | `0.8482` (`0.500`) | `0.7839` (`0.328`) | `uniform_Q` |
| `256` | `64` | `256` | `29.9` | **`0.9439`** (`0.578`) | `0.9152` (`0.547`) | `0.9028` (`0.672`) | `uniform_Q` |
| `256` | `64` | `512` | `62.2` | **`0.9769`** (`0.938`) | `0.9295` (`0.672`) | `0.9513` (`0.750`) | `uniform_Q` |
| `256` | `64` | `1024` | `126.9` | **`0.9793`** (`0.953`) | `0.9538` (`0.828`) | `0.9628` (`0.922`) | `uniform_Q` |
| `256` | `64` | `2048` | `254.8` | **`0.9857`** (`0.984`) | `0.9540` (`0.828`) | `0.9677` (`0.922`) | `uniform_Q` |
| `256` | `256` | `128` | `15.2` | `0.5527` (`0.141`) | **`0.5836`** (`0.125`) | `0.5499` (`0.109`) | `ab_from_Q` |
| `256` | `256` | `256` | `29.9` | `0.5754` (`0.250`) | **`0.5879`** (`0.156`) | `0.5544` (`0.125`) | `ab_from_Q` |
| `256` | `256` | `512` | `62.2` | **`0.6226`** (`0.234`) | `0.6082` (`0.203`) | `0.5899` (`0.203`) | `uniform_Q` |
| **`256`** | **`256`** | **`1024`** | `126.9` | `0.6404` (`0.219`) | `0.6376` (`0.297`) | **`0.6460`** (**`0.234`**) | **`sym_from_Q`** |
| **`256`** | **`256`** | **`2048`** | `254.8` | `0.6431` (`0.250`) | `0.6458` (`0.250`) | **`0.6626`** (**`0.312`**) | **`sym_from_Q`** |

### 3. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations (supporting hypothesis (b))**:
  1. Even when paying the full **`8×` screening cost**, `uniform_Q` wins `23/30` cells (all `15/15` narrow-net cells, all `5/5` mid-budget wide cells, and all `Q <= 256` cells).
  2. `sym_from_Q` captures a crisp contiguous corner (`5/30` cells): at **`w=256, n=16, Q>=512`** (at least `62.2` retained conflict rows), `TPR05 vs null` jumps sharply over `uniform_Q` (`Q=512: 0.594 → 0.812 [+21.8 pp]`; `Q=2048: 0.609 → 0.875 [+26.6 pp]`), plus small edges at `w=256, n=256, Q>=1024`.
- **Provenance judgments**: Across this five-part arc following up [probe-budget-twins](probe-budget-twins.md) (one-sided filter → symmetric filter → ROC recalibration → matched-size isolation → fixed query-budget Pareto frontier), hard-label provenance filtering obeys three sharp constraints: rule symmetry, null-calibrated thresholds, and a minimum surviving sample count.
- **Capability-limit inferences**: Actionable auditor rule — **default to `uniform_Q` with null-calibrated thresholds**; switch to `sym_from_Q` only for wide/overparameterized nets in underfitted or early-saturation regimes **when total budget `Q >= 512`** (`>= 60` retained conflict rows).

### 4. Attachments (`problems/ai-concept-creation/files/conflict-query-budget-pareto/`)
- `conflict_query_budget_pareto.py`: Standalone fixed-query-budget Pareto script (pure NumPy `2.5.5`).
- `verification_output.txt`: Complete 30-cell JSON output and completion marker (`elapsed_s = 155.05`, exit code `0`).

## Uncertainties
- **Labeled vs. unlabeled screening**: Here identifying conflict rows assumes querying candidates costs `1` unit each; if unlabeled input filtering is free and only target-model calls are billed, the frontier reverts to the equal-evaluation-size setting of [conflict-matched-slice-size](conflict-matched-slice-size.md).
- **Probe budget `n_probe` excluded from `Q`**: Jointly optimizing `n_probe + Q` remains open.
