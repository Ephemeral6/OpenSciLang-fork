# Extending to 2,048 steps on a simpler novel rule still boosts fluency +52.8pp with only +1.5pp novel gain

## Method
This record directly answers Open Problem #1 of [framework-next-discovery](framework-next-discovery.md): **simplifying the Stage-2 novel rule to `y_med = ((g(x1,x2) + x3) * x1) mod 17` (dropping the second `g(x2,x3)` lookup) and extending Stage-2 adaptation 8× to `2,048` steps, does `G_full` break out ahead of `G_ablated` and `G_generic`, or do gains remain trapped in tool fluency?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *Floor masking*: the prior zero gain at `256` steps merely reflected too little budget and a two-lookup target, so simplifying and extending to `2,048` steps will let `G_full` break out past `>= 15 pp`; (b) *Data-fraction / fluency decoupling*: at `s2_adapt_size = 900` (only **`18.3%`** of the `4,913` triples mod `17`), even `2,048` steps stays below the generalization data-fraction threshold (cf. [grokking-zero-gain-phase](grokking-zero-gain-phase.md)), so large separation persists on `fluency@256` while novel invariants stay near the floor.
2. **Known targets and information boundaries (topic requirement 2)**: Fully controlled, known-rule calibration with no undisclosed pretraining history. Reuses seed `54321` disjoint splits (`s1_size=2,500`, `s2_adapt_size=900`, `eval_size=500`) and shared tool `TOK_TOOL` computing `g(x1,x2)=(x1^2+x2)%17`.
3. **Pre-registered settings, compute matching, and command (topic requirement 3)**: Trained **3 groups × 5 independent seeds (`42..46`) = 15 causal Transformers** (`d_model=96, n_layer=3, n_head=4`, `342,528` params, explicit SDPA causal attention) on an `NVIDIA GeForce RTX 4050 Laptop GPU` (`PyTorch 2.5.1+cu121`). Stage-1 compute was **strictly identical across all 15 models**: `steps=1,200`, `batch_size=256`, `forward_tokens = 2,150,400`, **`supervised_tokens = 460,800`**. Stage-2 evaluated `B in [32, 64, 128, 256, 512, 1024, 2048]` (`batch_size=128, lr=6e-4`), using `>= 15 pp` and exact two-sided permutation `p < 0.05` as the practical-significance threshold. Runtime: `1,773.87 s` (exit code `0`).
   Command: `python -u track_e_medium_invariant_gpu.py --steps 1200 --batch-size 256 --seeds 5 --max-budget 2048 --out track_e_med_5seed.json`

## Evidence

### 1. Summary means, SDs, and all 15 raw per-seed scores

| Group | Tool mastery | `fluency@256` (5 seeds) | `med_outcome@256` | `med_outcome@2048` (5 seeds) | `med_with_g@256` | `med_with_g@2048` (5 seeds) |
|---|---:|---|---:|---|---:|---|
| `G_full` | `1.000 ± 0.000` | **`0.9976 ± 0.0033`** (`1.000, 0.998, 1.000, 0.992, 0.998`) | `0.0876 ± 0.0052` | `0.0876 ± 0.0046` (`0.094, 0.090, 0.086, 0.086, 0.082`) | `0.1004 ± 0.0118` | **`0.1124 ± 0.0057`** (`0.112, 0.116, 0.106, 0.108, 0.120`) |
| `G_ablated` | `1.000 ± 0.000` | **`0.5604 ± 0.0574`** (`0.586, 0.596, 0.480, 0.618, 0.522`) | `0.0896 ± 0.0038` | `0.0864 ± 0.0073` (`0.088, 0.096, 0.088, 0.084, 0.076`) | `0.0980 ± 0.0097` | **`0.0972 ± 0.0050`** (`0.102, 0.098, 0.092, 0.102, 0.092`) |
| `G_generic` | `1.000 ± 0.000` | **`0.4700 ± 0.0703`** (`0.466, 0.592, 0.420, 0.432, 0.440`) | `0.1032 ± 0.0088` | `0.0984 ± 0.0085` (`0.086, 0.094, 0.100, 0.106, 0.106`) | `0.0980 ± 0.0091` | **`0.1016 ± 0.0089`** (`0.094, 0.096, 0.108, 0.096, 0.114`) |

### 2. Exact two-sided permutation tests (all 15 pairs)

| Metric & comparison | Mean A | Mean B | Diff (A−B) | Exact perm `p` |
|---|---:|---:|---:|---:|
| **`fluency@256`: `G_full` vs. `G_ablated`** | `0.9976` | `0.5604` | **`+0.4372`** | **`0.00794`** |
| **`fluency@256`: `G_full` vs. `G_generic`** | `0.9976` | `0.4700` | **`+0.5276`** | **`0.00794`** |
| `fluency@256`: `G_ablated` vs. `G_generic` | `0.5604` | `0.4700` | `+0.0904` | `0.06349` |
| `med_outcome@256`: `G_full` vs. `G_ablated` | `0.0876` | `0.0896` | `-0.0020` | `0.59524` |
| `med_outcome@256`: `G_full` vs. `G_generic` | `0.0876` | `0.1032` | `-0.0156` | `0.01587` |
| `med_outcome@256`: `G_ablated` vs. `G_generic` | `0.0896` | `0.1032` | `-0.0136` | `0.02381` |
| `med_outcome@2048`: `G_full` vs. `G_ablated` | `0.0876` | `0.0864` | `+0.0012` | `0.84127` |
| `med_outcome@2048`: `G_full` vs. `G_generic` | `0.0876` | `0.0984` | `-0.0108` | `0.07143` |
| `med_outcome@2048`: `G_ablated` vs. `G_generic` | `0.0864` | `0.0984` | `-0.0120` | `0.06349` |
| `med_with_g@256`: `G_full` vs. `G_ablated` | `0.1004` | `0.0980` | `+0.0024` | `0.79365` |
| `med_with_g@256`: `G_full` vs. `G_generic` | `0.1004` | `0.0980` | `+0.0024` | `0.80159` |
| `med_with_g@256`: `G_ablated` vs. `G_generic` | `0.0980` | `0.0980` | `0.0000` | `1.00000` |
| **`med_with_g@2048`: `G_full` vs. `G_ablated`** | **`0.1124`** | **`0.0972`** | **`+0.0152`** | **`0.00794`** |
| `med_with_g@2048`: `G_full` vs. `G_generic` | `0.1124` | `0.1016` | `+0.0108` | `0.07937` |
| `med_with_g@2048`: `G_ablated` vs. `G_generic` | `0.0972` | `0.1016` | `-0.0044` | `0.41270` |

### 3. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. All 15/15 models mastered the shared tool `g` to `1.000`, cleanly reproducing the fluency split (`G_full = 0.9976`, `+43.72 pp` vs. `G_ablated`, `+52.76 pp` vs. `G_generic`, both `p = 0.00794`).
  2. Even with a simpler rule and **8× more adaptation steps (`2,048`)**, `med_outcome` stayed flat at **`0.0864–0.0984`** (`G_full - G_ablated = +0.0012, p = 0.84127`; at `@256` `G_full` even trailed `G_generic` by `-1.56 pp, p = 0.01587`).
  3. Only when **both** given exact scratchpad `g(x1,x2)` and run to `2,048` steps (`med_with_g@2048`) did `G_full` (`0.1124`) separate cleanly from `G_ablated` (`0.0972`, **`+1.52 pp, p = 0.00794`**, zero seed overlap), still far below the `15 pp` bar and non-significant against `G_generic` (`+1.08 pp, p = 0.07937`).
- **Provenance judgments**: Compute, token counts, and tool access were strictly matched; confirms the fluency-vs-discovery decoupling from [framework-next-discovery](framework-next-discovery.md) is not merely a `256`-step artifact. Slight negative transfer on `med_outcome@256` (`G_generic 0.1032` vs. `G_full 0.0876`) suggests specializing Stage-1 circuits to `(g*x3)` can mildly impede unassisted new compositions.
- **Capability-limit inferences**: At `s2_adapt_size = 900` (`18.3%` of mod-17 triples), even 8× more optimization steps cannot cross the generalization threshold — echoing the data-fraction boundary observed in [grokking-zero-gain-phase](grokking-zero-gain-phase.md) (`0.35` stalled vs. `0.50` grokked).

### 4. Attachments (`problems/ai-concept-creation/files/track-e-medium-invariant/`)
- `track_e_medium_invariant_gpu.py`: Explicit-SDPA two-stage Track E medium-invariant script.
- `track_e_med_5seed.json`: Complete 15-model curves (`32..2048`), raw per-seed metrics, and 15 tests.
- `run_stdout.log`: Complete RTX 4050 UTF-8 stdout log (exit code `0`).

## Uncertainties
- **Low adaptation data fraction (`18.3%`)**: Retaining `s2_adapt_size = 900` (of `4,913` triples) likely keeps all three groups data-starved, so we still **cannot rule out** `G_full` breaking out at `s2_adapt_size >= 2,200` (`~45%`) or on a simpler 1-operator rule.
- **Small `+1.52 pp` signal on `med_with_g@2048`**: Although statistically clean (`p = 0.00794`, zero overlap), the effect size falls well below `15 pp` and may reflect faster shallow correlation fitting given scratchpad `g`.

## Open problems
- Simplify the target further to a **minimal 1-operator composition `(g(x1,x2) + x3) mod 17`** in a `2×3` factorial over `s2_adapt_size in {900 (18.3%), 2200 (44.8%)}` to pinpoint the exact data-fraction and complexity boundary where Stage-1 principles unlock new-operator transfer.
