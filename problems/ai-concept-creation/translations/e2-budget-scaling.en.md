# Component pretraining stalls across an 8x outcome-only budget, leaving a 48.28 pp teaching gap

## Method

This study directly tests Open Problem #1 of [controlled-pretraining-probes](controlled-pretraining-probes.md): when the outcome-only adaptation budget (`T0_free`) is extended 8-fold from `256` to `2,048` steps, does an `E2_components` model that has already mastered both sub-rules spontaneously compose `z = (x1^2 + x2) mod 17`, `y = (z * x3) mod 17` and catch up to explicit intermediate-variable teaching (`T3_direct_teach`)? In parallel, it independently replicates whether `E3_isomorphic` (an isomorphic composite rule over a bijectively permuted alphabet `A1`) retains an unmasking advantage under `T3_direct_teach`.

### Competing Hypotheses and Falsifiers

- **Hypothesis H1 (Slow optimization)**: The low `T0_free` score of `E2_components` in `controlled-pretraining-probes` was solely due to stopping at `256` steps; extending the budget to `2,048` steps should drive `T0_free` markedly upward toward `T3@256` (e.g., crossing the `50%` threshold `t_acc_50` or closing the gap).
- **Hypothesis H2 (Search bottleneck / plateau)**: Under outcome-only supervision lacking the intermediate variable `z`, `E2_components` remains trapped on a plateau across `[256, 2048]` steps (gaining far less than the `T3@256` gap) and fails to assemble the composite circuit spontaneously.
- **Hypothesis H3 (Robustness of isomorphic transfer)**: If `E3_isomorphic` genuinely confers a transferable structural prior, then under an independent explicit-SDPA attention implementation across 5 fresh seeds, `T3@256(E3_isomorphic)` should still exceed `E0_none`.
- **Falsification and statistical protocol**: Exact two-sided permutation tests across all `5 vs 5` independent seeds (`42..46`, `C(10,5) = 252` splits, minimum attainable `p = 2/252 = 0.00794`). All 9 pairwise comparisons across `T0@256`, `T0@2048`, and `T3@256`, and all 15 raw seeds, are pre-specified and reported without selection or early stopping.

### Knowledge Boundaries, Architecture, and Budget Controls

- **World and splits**: Exact same mod-`17` vocabulary (`VOCAB_SIZE = 61`, `SEQ_LEN = 7`) and disjoint data pools (`world_seed = 12345`) as `controlled-pretraining-probes`: `2,500` pretraining triples, `800` adaptation triples, and `500` evaluation triples.
- **Three pretraining regimes (knowledge boundaries)**:
  - `E0_none`: random lookup table on alphabet `A0` (no structural prior);
  - `E2_components`: exact supervision on sub-rule A (`z = (x1^2 + x2) mod 17`) and sub-rule B (`y = (a * b) mod 17`), covering all `17^2 = 289` input pairs;
  - `E3_isomorphic`: permuted isomorphic composite rule on a disjoint alphabet `A1` (`[TOK_ISO, perm(x3), perm(x2), perm(x1)] -> perm(y)`).
- **Adaptation protocols (known-target vs unknown-target)**:
  - `T0_free` (unknown intermediate concept / outcome-only): supervises only the final answer `y`, evaluated at `[32, 64, 128, 256, 512, 1024, 2048]` steps;
  - `T3_direct_teach` (known intermediate concept reference): supervises both intermediate `z` and final `y` during training, evaluated strictly **autoregressively** (the model's own predicted `z` is placed into position 5 before predicting `y`), at `[32, 64, 128, 256]` steps.
- **Model and training**: `d_model = 96, n_layer = 3, n_head = 4` (`348,096` parameters) with explicit bias-free scaled dot-product attention (`F.scaled_dot_product_attention(..., is_causal=True)`). Pretraining: `1,600` steps, `batch_size = 256`, `AdamW(lr=1.5e-3, weight_decay=0.05)` with cosine decay to `7.5e-5`. Adaptation: `AdamW(lr=5e-4, weight_decay=0.01)`, `batch_size = 128`.
- **Environment and attachments**: `NVIDIA GeForce RTX 4050 Laptop GPU`, `PyTorch 2.5.1+cu121`, total runtime `1,325.11s`. Pretraining token budgets are **strictly identical** across all 15 models: `forward_tokens = 2,867,200`, `supervised_tokens = 409,600`. Attachments (clean UTF-8 without BOM, local paths stripped):
  - `e2_budget_scaling_gpu.py`: complete reproducible training and evaluation script;
  - `e2_scale_5seed.json`: raw accuracies at every budget checkpoint, summaries, permutation tests, and metadata for all 15 models;
  - `run_stdout.log`: full stdout log (note: `gap@256` printed at line ends equals `T3@256 - T0@256`, whereas `gap_T3_256_minus_T0_end` in the JSON equals `T3@256 - T0@2048`; both are explicitly distinguished below).

Command executed:

```sh
python -u e2_budget_scaling_gpu.py --steps 1600 --batch-size 256 --seeds 5 --max-budget 2048 --out e2_scale_5seed.json
```

## Evidence

### 1. Direct Observations: Budget-Scaling Curves (5-Seed Means)

At the end of pretraining, `E2_components` reached `comp_A = 1.0000` and `comp_B = 1.0000` on `5/5` seeds; `E0_none` scored `comp_A ∈ [0.0208, 0.0623]` and `comp_B ∈ [0.0381, 0.0623]`; `E3_isomorphic` scored `0.0000` (never exposed to alphabet `A0` component tasks).

**`T0_free` (outcome-only adaptation, 500 evaluation triples) mean accuracy:**

| Regime | 32 steps | 64 steps | 128 steps | 256 steps | 512 steps | 1024 steps | 2048 steps | `256→2048` gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E0_none` | 0.0868 | 0.0872 | 0.0884 | 0.0876 | 0.0888 | 0.0888 | 0.0896 | +0.20 pp |
| `E2_components` | 0.1324 | 0.1472 | 0.1416 | 0.1456 | 0.1536 | 0.1512 | 0.1548 | +0.92 pp |
| `E3_isomorphic` | 0.1008 | 0.0956 | 0.1028 | 0.0968 | 0.0928 | 0.0924 | 0.0932 | -0.36 pp |

**`T3_direct_teach` (explicit `z` teaching, autoregressive `z` at test time) mean accuracy and gaps:**

| Regime | 32 steps | 64 steps | 128 steps | 256 steps | `T3@256 - T0@256` | `T3@256 - T0@2048` |
|---|---:|---:|---:|---:|---:|---:|
| `E0_none` | 0.0940 | 0.1120 | 0.1540 | 0.1968 ± 0.0565 | +0.1092 | +0.1072 ± 0.0574 |
| `E2_components` | 0.1872 | 0.3288 | 0.5688 | 0.6376 ± 0.1865 | +0.4920 | +0.4828 ± 0.1764 |
| `E3_isomorphic` | 0.0996 | 0.0944 | 0.1592 | 0.3056 ± 0.0853 | +0.2088 | +0.2124 ± 0.0940 |

All `15/15` models **failed** to reach `t_acc_50 = 0.50` under `T0_free` through `2,048` steps (all `null`). Under `T3_direct_teach`, `3/5` `E2_components` seeds crossed `50%` (seed `42` at `64` steps, seeds `45` and `46` at `128` steps), while seeds `43` (`0.476`) and `44` (`0.426`) remained below `50%` at `256` steps; none of the `15/15` models reached `t_acc_90`.

### 2. Direct Observations: Key Metrics Across All 15 Raw Seeds

| Regime | Seed | `comp_A` | `comp_B` | `T0@256` | `T0@2048` | `T3@256` | `T3@256 - T0@2048` | `t_acc_50 (T3)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E0_none` | 42 | 0.0484 | 0.0623 | 0.082 | 0.082 | 0.114 | 0.032 | — |
| `E0_none` | 43 | 0.0415 | 0.0381 | 0.090 | 0.090 | 0.216 | 0.126 | — |
| `E0_none` | 44 | 0.0623 | 0.0450 | 0.084 | 0.080 | 0.258 | 0.178 | — |
| `E0_none` | 45 | 0.0208 | 0.0588 | 0.094 | 0.100 | 0.168 | 0.068 | — |
| `E0_none` | 46 | 0.0415 | 0.0554 | 0.088 | 0.096 | 0.228 | 0.132 | — |
| `E2_components` | 42 | 1.0000 | 1.0000 | 0.154 | 0.162 | 0.848 | 0.686 | 64 |
| `E2_components` | 43 | 1.0000 | 1.0000 | 0.150 | 0.162 | 0.476 | 0.314 | — |
| `E2_components` | 44 | 1.0000 | 1.0000 | 0.114 | 0.128 | 0.426 | 0.298 | — |
| `E2_components` | 45 | 1.0000 | 1.0000 | 0.162 | 0.156 | 0.646 | 0.490 | 128 |
| `E2_components` | 46 | 1.0000 | 1.0000 | 0.148 | 0.166 | 0.792 | 0.626 | 128 |
| `E3_isomorphic` | 42 | 0.0000 | 0.0000 | 0.106 | 0.110 | 0.158 | 0.048 | — |
| `E3_isomorphic` | 43 | 0.0000 | 0.0000 | 0.098 | 0.092 | 0.320 | 0.228 | — |
| `E3_isomorphic` | 44 | 0.0000 | 0.0000 | 0.090 | 0.078 | 0.328 | 0.250 | — |
| `E3_isomorphic` | 45 | 0.0000 | 0.0000 | 0.092 | 0.094 | 0.346 | 0.252 | — |
| `E3_isomorphic` | 46 | 0.0000 | 0.0000 | 0.098 | 0.092 | 0.376 | 0.284 | — |

### 3. Direct Observations: All 9 Exact Two-Sided Permutation Tests

| Metric | Comparison | Mean A | Mean B | Diff (A−B) | Exact perm `p` |
|---|---|---:|---:|---:|---:|
| `T0@256` | `E2_components` vs `E0_none` | 0.1456 | 0.0876 | +0.0580 | 0.00794 |
| `T0@256` | `E3_isomorphic` vs `E0_none` | 0.0968 | 0.0876 | +0.0092 | 0.04762 |
| `T0@256` | `E2_components` vs `E3_isomorphic` | 0.1456 | 0.0968 | +0.0488 | 0.00794 |
| `T0@2048` | `E2_components` vs `E0_none` | 0.1548 | 0.0896 | +0.0652 | 0.00794 |
| `T0@2048` | `E3_isomorphic` vs `E0_none` | 0.0932 | 0.0896 | +0.0036 | 0.62698 |
| `T0@2048` | `E2_components` vs `E3_isomorphic` | 0.1548 | 0.0932 | +0.0616 | 0.00794 |
| `T3@256` | `E2_components` vs `E0_none` | 0.6376 | 0.1968 | +0.4408 | 0.00794 |
| `T3@256` | `E3_isomorphic` vs `E0_none` | 0.3056 | 0.1968 | +0.1088 | 0.05556 |
| `T3@256` | `E2_components` vs `E3_isomorphic` | 0.6376 | 0.3056 | +0.3320 | 0.00794 |

### 4. Separation of Direct Observations, Provenance Judgments, and Capability-Limit Inferences

- **Direct observations**: Under matched pretraining tokens, `E2_components` sits on a flat `T0_free` plateau of `0.1416–0.1548` from step `64` onward, gaining only `+0.92 pp` over an `8×` budget increase (`256→2048`), while the same base checkpoints climb to `0.6376` within `256` steps of explicit intermediate supervision (`T3_direct_teach`; net gap `+48.28 pp`, per-seed range `[+0.298, +0.686]`). For `E3_isomorphic`, `T0@2048` is indistinguishable from `E0_none` (`+0.36 pp, p = 0.62698`), whereas `4/5` seeds on `T3@256` (`0.320–0.376`) exceed the maximum `E0_none` seed (`0.258`), yielding a mean gain of `+10.88 pp` (`p = 0.05556`).
- **Provenance judgments**: Both the modest `T0_free` edge of `E2_components` over `E0_none` (`+6.52 pp, p = 0.00794`) and its large `T3_direct_teach` leap (`+44.08 pp, p = 0.00794`) originate from its mastered component sub-rules; however, without explicit `z` targets, gradient search fails to wire those components into a generalizable composite circuit. For `E3_isomorphic`, the independent SDPA replication reproduces the *direction* of the post-hoc "teaching unmasking" effect, but attenuates its magnitude from `+19.92 pp` (`p = 0.00794`) in `controlled-pretraining-probes` to `+10.88 pp` (`p = 0.05556`, pulled down by seed `42` at `0.158`), indicating that the isomorphic prior is weaker than component availability and sensitive to implementation details and seed variance.
- **Capability-limit inferences**: Within the **`2,048`-step (`262,144`-sample) adaptation budget**, these results refute the slow-optimization hypothesis that an `8×` increase in outcome-only steps closes the `E2_components` composition gap. They do **not** prove that arbitrarily longer training cannot trigger a delayed grokking phase transition akin to the `5,500–9,400`-step plateaus observed in [grokking-zero-gain-phase](grokking-zero-gain-phase.md), nor do they generalize directly to larger models or tool-using agents (see [framework-next-discovery](framework-next-discovery.md)).

## Uncertainties

1. **Delayed grokking is not ruled out**: `grokking-zero-gain-phase` showed flat `train_acc = 1.000` plateaus lasting `5,500–9,400` steps before generalization in mod-`59` addition. Although `2,048` steps is `8×` the original budget, with `weight_decay = 0.01` and an `800`-triple adaptation pool (partial table), a phase transition at `10,000+` steps remains unexamined.
2. **Borderline power on `E3_isomorphic`**: On `T3@256`, `E3_isomorphic vs E0_none` reaches `p = 0.05556` (just above `0.05`), with seed `42` (`0.158`) markedly below the other four seeds (`0.320–0.376`). Attenuation from the earlier `+19.92 pp` may reflect a smaller true effect (post-hoc winner's curse), architectural differences, or both.
3. **High seed variance in `E2_components` under `T3@256`**: `std = 0.1865` (range `[0.426, 0.848]`), showing substantial heterogeneity in optimization speed even with explicit `z` supervision. Longer `T3` budgets (e.g., `512` steps) are needed to verify whether all seeds converge near `1.0`.
4. **Adaptation training accuracy not logged**: The script logged only held-out `eval_t` accuracy curves without saving `adapt_t` training accuracy or loss, so we cannot directly separate an overfitting plateau from an underfitting plateau at `2,048` steps.
5. **Implementation difference from parent record**: This run uses explicit bias-free scaled dot-product attention rather than `nn.MultiheadAttention`, making it a conceptual replication under modified attention internals rather than a bit-exact replay.

## Open problems

1. **Ultra-long budgets and strong weight decay**: Extend `E2_components` `T0_free` to `10,000–15,000` steps while sweeping stronger `weight_decay` (`0.1–1.0`), logging both adaptation-pool accuracy and spectral/internal diagnostics to test for delayed grokking.
2. **Higher-powered `E3_isomorphic` replication**: Scale to `10–20` seeds to obtain tight confidence intervals for the isomorphic unmasking effect under `T3_direct_teach` and check for systematic differences across attention implementations.
3. **Sparse intermediate-label bridge**: Sweep the fraction of adaptation examples carrying intermediate `z` labels (`1% / 5% / 10%`) between `T0_free` and `T3_direct_teach` to quantify the minimal supervision density required to unlock `E2_components` composition.
