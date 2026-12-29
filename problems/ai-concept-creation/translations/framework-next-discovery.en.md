# Under matched tools and compute, full principle boosts tool fluency by +62.7pp with 0pp gain on a novel invariant

## Method
Directly addressing **Track E** of topic `ai-concept-creation` (“Does a new framework change the next discovery?”), we gave all three randomized groups identical access to the same executable tool `g(x1, x2) = (x1^2 + x2) mod 17`, matched both forward and supervised token counts exactly, varied only the auxiliary representation (full principle, key-step-ablated principle, or length-matched generic advice), and **separately measured** tool fluency versus discovery of a novel second-order invariant in a held-out Stage-2 environment.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests where the downstream advantage of a complete principle originates — (a) greater fluency using the shared tool inside the original question space (`fluency_given_g`) vs. (b) discovering a genuinely novel second-order compositional invariant (`novel_outcome`, `novel_with_g`). Significant gains (`>= 15 pp`, `p < 0.05`) on `novel_outcome` or `novel_with_g` would support expressibility transfer; separation solely on `fluency_given_g` indicates tool fluency alone.
2. **Known targets and information boundaries (Topic Requirement 2)**: Controlled-training experiment with fully known ground-truth rules and zero undisclosed pretraining history. Fixed seed `54321` partitions the `4,913` triples mod `P=17` into disjoint pools: `s1_size=2,500`, `s2_adapt_size=900`, `eval_size=500`. Half of every Stage-1 batch practices the shared tool `TOK_TOOL` (`g(x1,x2)=(x1^2+x2)%17`); the other half supplies:
   - `G_full`: `[TOK_STAGE1, x1, x2, x3, SEP, g(x1,x2), (g(x1,x2)*x3)%17]` (complete structural principle);
   - `G_ablated`: `[TOK_STAGE1, x1, x2, x3, SEP, g_bad(x1,x2), (g(x1,x2)*x3)%17]`, `g_bad=(x1^2-x2)%17` (length- and supervision-matched, corrupted key step);
   - `G_generic`: `[TOK_GENERIC, x1, x2, x3, SEP, x1, (x1+x2+x3)%17]` (length- and supervision-matched generic arithmetic advice).
3. **Pre-specified conditions, compute matching, and stopping rules (Topic Requirement 3)**: Trained **3 groups × 5 independent seeds (`42..46`) = 15 causal Transformers** (`d_model=96, n_layer=3, n_head=4`, `342,528` parameters) on an `NVIDIA GeForce RTX 4050 Laptop GPU` (`PyTorch 2.5.1+cu121`). Stage-1 compute was **strictly identical across all three groups**: `steps=1,200`, `batch_size=256`, `forward_tokens = 2,150,400`, and **`supervised_tokens = 460,800`**. Stage-2 evaluated on `B in [16, 32, 64, 128, 256]` steps (`batch_size=128, lr=6e-4`):
   - **Tool fluency** (`fluency_given_g`): unseen triples in original space given exact `g(x1, x2)`;
   - **Novel second-order invariant** (`novel_outcome` and `novel_with_g`): $y_{\mathrm{novel}}=((g(x_1,x_2)+g(x_2,x_3))\cdot x_1)\bmod 17$ (without and with scratchpad `g(x1,x2)`).
   Total elapsed time: `1,198.8 s` (`20m09s`).
4. **Command**:
   `python -u framework_next_discovery_gpu.py --steps 1200 --batch-size 256 --seeds 5 --max-budget 256 --out results_summary.json` (exit code `0`).

## Evidence

### 1. Summary means, SDs, and all 15 raw per-seed scores

| Group | Tool mastery `tool_acc_after_s1` | Tool fluency `fluency@256` (5 seeds) | Novel invariant `novel_outcome@256` (5 seeds) | Novel w/ `g` `novel_with_g@256` (5 seeds) |
|---|---:|---|---|---|
| `G_full` | `1.000 ± 0.000` (5/5 at 1.0) | **`0.9984 ± 0.0017`** (`1.0, 0.998, 1.0, 0.996, 0.998`) | `0.0992 ± 0.0046` (`0.104, 0.094, 0.098, 0.104, 0.096`) | `0.0948 ± 0.0106` (`0.080, 0.104, 0.094, 0.106, 0.090`) |
| `G_ablated` | `1.000 ± 0.000` (5/5 at 1.0) | **`0.5568 ± 0.0484`** (`0.612, 0.592, 0.554, 0.538, 0.488`) | `0.1032 ± 0.0070` (`0.108, 0.110, 0.104, 0.092, 0.102`) | `0.1012 ± 0.0100` (`0.112, 0.112, 0.094, 0.092, 0.096`) |
| `G_generic` | `1.000 ± 0.000` (5/5 at 1.0) | **`0.3712 ± 0.0567`** (`0.288, 0.372, 0.378, 0.448, 0.370`) | `0.1048 ± 0.0046` (`0.110, 0.106, 0.100, 0.108, 0.100`) | `0.0916 ± 0.0067` (`0.094, 0.090, 0.102, 0.086, 0.086`) |

### 2. Exact two-sided permutation tests (all 9 pairs)

| Metric & comparison | Mean A | Mean B | Diff (A−B) | Exact perm `p` |
|---|---:|---:|---:|---:|
| **`fluency@256`: `G_full` vs. `G_ablated`** | `0.9984` | `0.5568` | **`+0.4416`** | **`0.00794`** |
| **`fluency@256`: `G_full` vs. `G_generic`** | `0.9984` | `0.3712` | **`+0.6272`** | **`0.00794`** |
| **`fluency@256`: `G_ablated` vs. `G_generic`** | `0.5568` | `0.3712` | **`+0.1856`** | **`0.00794`** |
| `novel_outcome@256`: `G_full` vs. `G_ablated` | `0.0992` | `0.1032` | `-0.004` | `0.37302` |
| `novel_outcome@256`: `G_full` vs. `G_generic` | `0.0992` | `0.1048` | `-0.0056` | `0.11905` |
| `novel_outcome@256`: `G_ablated` vs. `G_generic` | `0.1032` | `0.1048` | `-0.0016` | `0.77778` |
| `novel_with_g@256`: `G_full` vs. `G_ablated` | `0.0948` | `0.1012` | `-0.0064` | `0.38095` |
| `novel_with_g@256`: `G_full` vs. `G_generic` | `0.0948` | `0.0916` | `+0.0032` | `0.62698` |
| `novel_with_g@256`: `G_ablated` vs. `G_generic` | `0.1012` | `0.0916` | `+0.0096` | `0.15079` |

Central finding: **All 15/15 models** mastered the shared tool `g` to **`100.0%`**. Yet Stage-2 produced a **zero-overlap three-tier split on tool fluency** (`0.9984 > 0.5568 > 0.3712`, every pair `p = 0.00794`) alongside **complete collapse to `0.0916–0.1048` on the novel second-order invariant** regardless of scratchpad `g` (all `p >= 0.11905`).

### 3. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Per-seed metrics for all 15 models, strictly equal forward/supervised tokens (`2,150,400 / 460,800`), and all 9 exact permutation tests (`results_summary.json`, `run_stdout.log`).
- **Provenance judgments**: Fully controlled, compute-matched Stage-1 exposures; confirms empirically that **tool fluency (`+62.72 pp`) and novel second-order invariant discovery (`0 pp`) decouple completely**.
- **Capability-limit inferences**: Within a 256-step adaptation budget and 342K-parameter scale, even full structural instruction plus 100% tool mastery yields **100% fluency gain and 0% novel-invariant transfer**. Conflating tool fluency with new-discovery power would severely overstate framework transfer (echoing `CE-3S` in [indicator-counterexamples](indicator-counterexamples.md) and [controlled-pretraining-probes](controlled-pretraining-probes.md)).

### 4. Attachments (`problems/ai-concept-creation/files/framework-next-discovery/`)
- `framework_next_discovery_gpu.py`: GPU-vectorized two-stage Track E experiment and permutation-test script.
- `results_summary.json`: Complete per-seed metrics, summaries, and all 9 tests.
- `run_stdout.log`: Complete RTX 4050 stdout log (exit code `0`).

## Uncertainties
- The Stage-2 novel invariant `((g(x1,x2)+g(x2,x3))*x1)%17` remained at the floor (`~0.09–0.10`, slightly above `1/17 ≈ 0.059`) for all three groups within 256 steps; this study **cannot rule out** `G_full` breaking out first at much larger budgets (`2,048–8,192` steps) or larger model scales.
- Open-ended natural-language question posing was not included; a fixed second-order algebraic invariant serves as proxy for expressibility beyond Stage 1.
- Because `G_ablated` retained the true outcome `y1` while corrupting only the intermediate `g_bad`, it still beat `G_generic` by `+18.56 pp` on `fluency@256`, showing partial supervision can boost tool-calling fluency indirectly.

## Open problems
- Test an intermediate-difficulty novel invariant (e.g., `((g(x1,x2)+x3)*x1)%17`) and extend Stage-2 budgets to `2,048+` steps to see whether `G_full` merely accelerates convergence or unlocks qualitatively new discovery.
- Incorporate the separate `Tool-Fluency` vs. `Novel-Invariant` dual metrics into the downstream evaluation panel of [blind-evaluator-protocol](blind-evaluator-protocol.md).
