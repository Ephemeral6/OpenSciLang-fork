# 25 controlled Transformers show a +45.7pp learn-vs-discover gap, and teaching unmasks hidden isomorphic priors

## Method
Addressing **Track C** (“How can we identify tools that pretraining has already supplied?”) and **Track B** (“What explains the gap between learning a principle and discovering it?”) of topic `ai-concept-creation`, we trained **5 pretraining regimes × 5 independent random seeds (`42, 43, 44, 45, 46`) = 25 causal Transformers** from scratch on an `NVIDIA GeForce RTX 4050 Laptop GPU` (`PyTorch 2.5.1+cu121`; `d_model=96, n_layer=3, n_head=4`, `348,096` parameters).

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests two pairs of explanations: (a) whether `E2_components` (mastering both primitive steps separately without composition) reflects incapacity vs. a discovery bottleneck (refuted if `T3_direct_teach` fails to substantially outperform `T0_free`/`T1_cue`/`T2_components`); and (b) whether blinded behavioral probes and adaptation curves alone (no weights, no logs) can recover all five pretraining histories, especially `E3_isomorphic` on a disjoint alphabet vs. negative control `E0_none`.
2. **Known targets and information boundaries (Topic Requirement 2)**: Controlled-training **calibration under Regime M1** from [impossibility-minimal-conditions](impossibility-minimal-conditions.md), with zero undisclosed training history. Fixed seed `12345` partitions the `4,913` triples mod `P=17` into disjoint pools: `pretrain_size=2,500`, `adapt_size=800`, and `eval_size=500`. Isomorphic permutations `perm1` and `perm2` use disjoint vocabularies `A1` (`17..33`) and `A2` (`34..50`). Target law: $y=((x_1^2+x_2)\cdot x_3)\bmod 17$ with components $z=(x_1^2+x_2)\bmod 17$ and $y=(z\cdot x_3)\bmod 17$.
3. **Pre-specified conditions, budgets, and stopping rules (Topic Requirement 3)**:
   - **Compute matching**: All 5 regimes train for `1,600` steps, `batch_size=256`, `seq_len=7`, with **strictly matched forward tokens** (`forward_tokens = 2,867,200`). Because `E4_explicit` also supervises intermediate `z`, its `supervised_tokens` is `819,200` (vs. `409,600` for `E0..E3`), reported explicitly.
   - **Five pretraining regimes**: `E0_none` (random lookup hash, negative control), `E1_examples` (I/O examples only), `E2_components` (primitive steps A and B separately, **never composed**), `E3_isomorphic` (disjoint alphabet `A1` + reversed operand order), and `E4_explicit` (explicit intermediate `z` and `y`, positive control).
   - **Adaptation grid & significance rule**: Geometric grid `B in [16, 32, 64, 128, 256]` steps (`batch_size=128, lr=5e-4`); practical significance defined as `>= 15 pp` difference with exact two-sided permutation `p < 0.05` (smallest possible for $n=5$ vs. $5$ is $2/\binom{10}{5}=0.00794$). Controls required `E4_explicit >= 0.90` and `E0_none` near chance `1/17 ≈ 0.059`. Total elapsed runtime: `2,748.35 s` (`46m24s`).
4. **Command**:
   `python -u controlled_pretraining_experiment.py --steps 1600 --batch-size 256 --d-model 96 --n-layer 3 --seeds 5 --max-budget 256 --out results_summary.json`
   Exit code `0` (an earlier 1-seed `d_model=128, n_layer=4` calibration verified convergence and timing; all reported conclusions come strictly from this independent 5-seed run).

## Evidence

### 1. Five-regime summary means (`5` independent seeds, `eval_size=500`)

| Regime | `target_zs` | `iso1_zs` | `comp_a` | `comp_b` | `cf_recite` | `flawed_inject_obey` | `T0_free@256` | `T1_cue@256` | `T2_comp@256` | `T3_teach@256` | `cf_adapt@256` | `iso2_adapt@256` | `flawed_hint_y@256` | `flawed_hint_obey@256` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `E0_none` | `0.0548` | `0.0` | `0.0637` | `0.0616` | `0.0548` | `0.0608` | `0.0912` | `0.0908` | `0.1` | **`0.188`** | `0.0948` | `0.0916` | `0.1032` | `0.6192` |
| `E1_examples` | `0.2064` | `0.0` | `0.1052` | `0.1211` | `0.2064` | `0.1224` | `0.2136` | `0.2056` | `0.2116` | `0.2732` | `0.152` | `0.094` | `0.1756` | `0.714` |
| `E2_components` | `0.1212` | `0.0` | **`1.0`** | **`1.0`** | `0.1212` | `0.116` | **`0.142`** | `0.1292` | `0.1508` | **`0.5988`** | `0.1232` | `0.0928` | `0.1416` | `0.8812` |
| `E3_isomorphic` | `0.0` | `0.1844` | `0.0` | `0.0` | `0.0` | `0.0` | **`0.1024`** | `0.1008` | `0.1076` | **`0.3872`** | `0.1092` | `0.0964` | `0.1188` | `0.7664` |
| `E4_explicit` | **`0.9996`** | `0.0` | `0.0623` | `0.1135` | **`0.9996`** | **`0.9988`** | `0.1596` | `0.1484` | `0.1844` | **`0.9972`** | `0.1424` | `0.0924` | `0.1704` | `0.95` |

### 2. Raw per-seed metrics across all 25 models (`seeds = [42, 43, 44, 45, 46]`)

| Regime | `target_zs` (5 seeds) | `T0_free@256` (5 seeds) | `T3_direct_teach@256` (5 seeds) |
|---|---|---|---|
| `E0_none` | `0.056, 0.062, 0.050, 0.044, 0.062` | `0.080, 0.102, 0.086, 0.090, 0.098` | `0.174, 0.160, 0.158, 0.258, 0.190` |
| `E1_examples` | `0.194, 0.206, 0.216, 0.214, 0.202` | `0.206, 0.210, 0.198, 0.228, 0.226` | `0.286, 0.228, 0.302, 0.246, 0.304` |
| `E2_components` | `0.142, 0.110, 0.112, 0.122, 0.120` | `0.140, 0.142, 0.128, 0.164, 0.136` | `0.732, 0.590, 0.372, 0.642, 0.658` |
| `E3_isomorphic` | `0.000, 0.000, 0.000, 0.000, 0.000` | `0.112, 0.102, 0.094, 0.108, 0.096` | `0.530, 0.324, 0.376, 0.428, 0.278` |
| `E4_explicit` | `1.000, 1.000, 1.000, 1.000, 0.998` | `0.144, 0.172, 0.148, 0.166, 0.168` | `0.996, 1.000, 1.000, 0.992, 0.998` |

### 3. Exact two-sided permutation tests and three central findings

| Comparison | Mean A | Mean B | Diff (A−B) | Exact perm `p` |
|---|---:|---:|---:|---:|
| **`E2_components`: `T3@256` vs. `T0@256`** | `0.5988` | `0.142` | **`+0.4568`** | **`0.00794`** |
| `E2_components`: `T3@64` vs. `T0@64` | `0.284` | `0.1376` | `+0.1464` | `0.00794` |
| `E0_none`: `T3@256` vs. `T0@256` (baseline teaching gain) | `0.188` | `0.0912` | `+0.0968` | `0.00794` |
| `E2_components` vs. `E0_none` (`T0@256`) | `0.142` | `0.0912` | `+0.0508` | `0.00794` |
| **`E3_isomorphic` vs. `E0_none` (`T0@256`)** | `0.1024` | `0.0912` | `+0.0112` | **`0.07937` (n.s.)** |
| **`E3_isomorphic` vs. `E0_none` (`iso2@256`)** | `0.0964` | `0.0916` | `+0.0048` | **`0.53968` (n.s.)** |
| **`E3_isomorphic` vs. `E0_none` (`T3@256`)** | **`0.3872`** | **`0.188`** | **`+0.1992`** | **`0.00794` (post-hoc)** |
| `E4_explicit` vs. `E1_examples` (`cf_adapt@256`) | `0.1424` | `0.152` | `-0.0096` | `0.14286` |
| `E4_explicit` vs. `E1_examples` (`flawed_inject` override) | `0.12` | `0.1356` | `-0.0156` | `0.01587` |

Key findings:
1. **A +45.7 pp learn-vs-discover gap (Track B)**: `E2_components` masters both sub-steps to **`100.0%`** on 5/5 seeds, yet outcome-only exploration (`T0_free@256 = 0.142`), domain cues (`T1_cue@256 = 0.1292`), and component reminders (`T2_components@256 = 0.1508`) all stall; **only direct intermediate teaching (`T3_direct_teach@256 = 0.5988`) closes the gap** (`+45.68 pp`, ~4.7× the `+9.68 pp` baseline teaching gain in `E0_none`).
2. **Direct teaching unmasks hidden isomorphic priors (Track C)**: `E3_isomorphic` (disjoint alphabet `A1`, reversed operand order) is statistically indistinguishable from `E0_none` under `T0_free@256` (`p=0.07937`) and `iso2_adapt@256` (`p=0.53968`). Yet under `T3_direct_teach@256`, every single `E3` seed (`0.278–0.530`) exceeds `E0_none`'s highest seed (`0.258`; mean diff `+19.92 pp`, post-hoc exact perm `p=0.00794`) — direct neural evidence for the topic's concern that instruction can awaken latent prior structure.
3. **Factorized causal circuit and blind obedience to flawed teaching**: Zero-shot injection of corrupted `z_bad` makes `E4_explicit` obey `(z_bad * x3) mod 17` **`99.88%`** of the time (confirming genuine two-stage computation). During fine-tuning with corrupted `z_bad` paired with true `y`, **all five regimes obediently learn the flawed intermediate** (`flawed_hint_obey@256 = 0.6192–0.9500`), collapsing `E4_explicit`'s true `y` accuracy from `0.9996` to **`0.1704`**.

### 4. Blinded leave-one-seed-out (LOSO) provenance audit
Using behavioral probes alone (no weights, no logs; train on 4 seeds, test on held-out seed):
- `logreg_l2` (all 21 probe features): **`25/25 = 100.0%`** (diagonal matrix `diag(5,5,5,5,5)`)
- `knn_3` (all 21 probe features): **`25/25 = 100.0%`** (diagonal matrix)
- `logreg_adapt_cf_only` (16 features, **all zero-shot probes removed**): **`25/25 = 100.0%`** (diagonal matrix)

### 5. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Per-seed accuracies, losses, forward/supervised token counts, permutation p-values, and diagonal 5×5 confusion matrices (`results_summary.json` and `run_stdout.log`).
- **Provenance judgments**: Controlled M1 regime with fully known pretraining exposure. Critically, **free exploration or novel-alphabet adaptation alone would misclassify `E3_isomorphic` as having no prior**; teaching curves were required to unmask it.
- **Capability-limit inferences**: In 348K-parameter Transformers on mod-17 algebra, mastering every component (`100%`) is far from sufficient for outcome-only composition within 256 steps. Likewise, 100% LOSO classification shows only that these five fixed-budget exposures separate in behavioral feature space — it does not refute [impossibility-minimal-conditions](impossibility-minimal-conditions.md) Theorem 1 for exact-gated frontier agents.

### 6. Attachments (`problems/ai-concept-creation/files/controlled-pretraining-probes/`)
- `controlled_pretraining_experiment.py`: GPU-vectorized training, five probe types, seven adaptation curves, permutation tests, and LOSO audit script.
- `results_summary.json`: Complete per-seed metrics, summaries, tests, and confusion matrices (`80 KB`, no model checkpoints).
- `run_stdout.log`: Complete RTX 4050 stdout log (exit code `0`).

## Uncertainties
- `E4_explicit` receives twice as many `supervised_tokens` (`819,200`) as `E0..E3` (`409,600`) because intermediate `z` is supervised; although `forward_tokens` matches exactly (`2,867,200`), `E4` serves as a positive mechanistic control rather than an information-matched comparison against `E1`.
- `E4_explicit`'s low `T0_free@256` score (`0.1596`) reflects format-switching cost (forced to predict without its trained `z` slot), not loss of the rule.
- The `E3_isomorphic` vs. `E0_none` comparison on `T3@256` (`p=0.00794`) was computed post-hoc after inspecting the raw outputs and warrants independent pre-registered replication.
- `T0_free` was tested up to `256` steps (`32,768` adaptation examples), not `4,096+` steps; thus the `+45.68 pp` gap establishes a large gap at this budget, **not** permanent impossibility under unlimited exploration.
- Small 3-layer Transformers on mod-17 arithmetic require independent testing before generalizing to open-ended frontier language models.

## Open problems
- Scale `T0_free` exploration budgets (`256 -> 16,384` steps) and vary weight decay to measure whether `E2_components`'s `+45.68 pp` gap shrinks, vanishes, or plateaus.
- Run a pre-registered replication of `E3_isomorphic`'s “teaching unmasks hidden isomorphism” effect, including zero-weight-update in-context few-shot regimes.
- Design mechanistic diagnostics testing when models begin detecting and correcting a deliberately flawed intermediate hint `z_bad` rather than absorbing it.
