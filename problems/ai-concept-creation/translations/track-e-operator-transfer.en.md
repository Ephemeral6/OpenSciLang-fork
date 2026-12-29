# Double dissociation across coverage: +x3 operator prior beats tool prior by 25.7 pp

## Method

Continuing [track-e-medium-invariant](track-e-medium-invariant.md) and [framework-next-discovery](framework-next-discovery.md), this study strips the Stage-2 novel rule down to the **minimal 1-operator composition** `y_min = (g(x1, x2) + x3) mod 17` (sharing the pretrained tool `g(x1, x2) = (x1^2 + x2) mod 17`) and evaluates a **3 Stage-1 groups × 2 Stage-2 data-coverage pools (`900` = `18.3%` vs `2,200` = `44.8%`)** factorial across `5` independent seeds (`42..46`) to map the coverage boundary and disentangle "tool-invocation prior" from "surface-operator prior."

### Competing Hypotheses and Falsifiers

- **Hypothesis H1 (Pure data-coverage threshold)**: The floor observed at `s2_900` in `track-e-medium-invariant` was due solely to low `18.3%` table coverage; expanding to `s2_2200` (`44.8%`) should lift all groups off the floor.
- **Hypothesis H2 (Abstract principle transfer)**: If `G_full` succeeds via an abstract principle of invoking the shared tool to build novel rules, it should consistently beat both `G_ablated` and `G_generic` under both `min_outcome` and `min_with_g`.
- **Hypothesis H3 (Surface-operator overlap dominance)**: Because `G_generic` supervises `yg = (x1 + x2 + x3) mod 17` (lacking tool `g`, yet **directly containing the modular-addition tail operator `+ x3 mod 17`**), whereas `G_full` and `G_ablated` supervise `y1 = (· * x3) mod 17` (multiplication), surface-operator overlap should allow `G_generic` to outperform `G_full` and `G_ablated` on outcome-only `min_outcome`, while `G_full` should dominate `min_with_g` (especially at low coverage `s2_900`) by virtue of its accurate intermediate-variable prior.
- **Statistical protocol**: Exact two-sided permutation tests across all `5 vs 5` independent seeds (`C(10,5) = 252` splits, minimum attainable `p = 0.00794`). All 12 pairwise comparisons and all 15 raw seeds are reported without selection.

### Knowledge Boundaries, Compute Matching, and Setup

- **Disjoint splits**: `world_seed = 54321` shuffles all `4,913` mod-`17` triples into `s1_t = all_t[:2200]`, `s2_900 = all_t[2200:3100]`, `s2_2200 = all_t[2200:4400]`, and strictly disjoint held-out `eval_t = all_t[4400:]` (`513` triples).
- **Three Stage-1 regimes (known-target, controlled training history)**:
  - `G_full`: supervises `[TOK_STAGE1, x1, x2, x3, SEP, g, (g*x3)%17]` (correct tool intermediate + multiplicative tail);
  - `G_ablated`: supervises `[TOK_STAGE1, x1, x2, x3, SEP, gb, (g*x3)%17]` with `gb = (x1^2 - x2) mod 17` (corrupted intermediate + multiplicative tail);
  - `G_generic`: supervises `[TOK_GENERIC, x1, x2, x3, SEP, x1, (x1+x2+x3)%17]` (unrelated intermediate `x1` + **additive tail `+ x3`**).
- **Two Stage-2 adaptation protocols (`TOK_NOVEL`, budgets `[32, 64, 128, 256, 512, 1024]`)**:
  - `min_outcome` (unknown intermediate / outcome-only): supervises only `y_min = (g(x1,x2)+x3)%17`;
  - `min_with_g` (known intermediate reference): supervises both `g` and `y_min` during training, evaluated strictly **autoregressively** (the model predicts `g` itself before predicting `y_min`).
- **Model, environment, and exact compute matching**: `TinyTransformer` (`d_model = 96, n_layer = 3, n_head = 4`, explicit causal SDPA) on `NVIDIA GeForce RTX 4050 Laptop GPU`, `PyTorch 2.5.1+cu121`, total runtime `1,589.98 s`. Stage-1 token budgets are **strictly identical** across all 15 models: `forward_tokens = 2,150,400`, `supervised_tokens = 460,800`, with `tool_acc = 1.0000` (`15/15`).
- **Attachments (clean UTF-8 without BOM, 0 local paths)**:
  - `track_e_operator_transfer_gpu.py`: complete experiment script;
  - `track_e_op_5seed.json`: full learning curves, summaries, 12 permutation tests, and raw records for all 15 models;
  - `run_stdout.log`: full stdout log.

Command executed:

```sh
python -u track_e_operator_transfer_gpu.py --steps 1200 --batch-size 256 --seeds 5 --max-budget 1024 --out track_e_op_5seed.json
```

## Evidence

### 1. Direct Observations: Double Dissociation Summary (`B = 1024`, 5-Seed Mean ± SD)

| Stage-1 group | `s2_900` `min_outcome@1024` | `s2_900` `min_with_g@1024` | `s2_2200` `min_outcome@1024` | `s2_2200` `min_with_g@1024` |
|---|---:|---:|---:|---:|
| `G_full` | `0.1053 ± 0.0137` | **`0.8686 ± 0.0314`** | `0.3981 ± 0.0524` | **`0.9996 ± 0.0008`** |
| `G_ablated` | `0.1310 ± 0.0155` | `0.4526 ± 0.0344` | `0.2936 ± 0.0329` | `0.9681 ± 0.0089` |
| `G_generic` | **`0.1918 ± 0.0573`** | `0.4803 ± 0.0901` | **`0.6554 ± 0.1722`** | `0.9712 ± 0.0347` |

**Mean learning curves across `[32, 64, 128, 256, 512, 1024]`:**

| Group | Pool / Protocol | 32 | 64 | 128 | 256 | 512 | 1024 | Seeds >=50% | Seeds >=90% |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `G_full` | `s2_900` / `outcome` | 0.0604 | 0.0674 | 0.0733 | 0.0975 | 0.0982 | 0.1053 | 0/5 | 0/5 |
| `G_full` | `s2_900` / `with_g` | 0.2425 | 0.5524 | 0.8253 | 0.8565 | 0.8604 | 0.8686 | 5/5 (step 64) | 1/5 (step 256) |
| `G_full` | `s2_2200` / `outcome` | 0.0635 | 0.0592 | 0.0760 | 0.1493 | 0.3127 | 0.3981 | 0/5 | 0/5 |
| `G_full` | `s2_2200` / `with_g` | 0.2413 | 0.5844 | 0.9836 | 0.9981 | 0.9996 | 0.9996 | 5/5 (step 64) | 5/5 (step 128) |
| `G_ablated` | `s2_900` / `outcome` | 0.0604 | 0.0674 | 0.0951 | 0.1139 | 0.1185 | 0.1310 | 0/5 | 0/5 |
| `G_ablated` | `s2_900` / `with_g` | 0.1049 | 0.2390 | 0.3801 | 0.4167 | 0.4359 | 0.4526 | 0/5 | 0/5 |
| `G_ablated` | `s2_2200` / `outcome` | 0.0608 | 0.0569 | 0.0772 | 0.1591 | 0.2507 | 0.2936 | 0/5 | 0/5 |
| `G_ablated` | `s2_2200` / `with_g` | 0.1084 | 0.2713 | 0.7813 | 0.9423 | 0.9548 | 0.9681 | 5/5 (step 128) | 5/5 (step 256) |
| `G_generic` | `s2_900` / `outcome` | 0.1018 | 0.1423 | 0.1669 | 0.1786 | 0.1821 | 0.1918 | 0/5 | 0/5 |
| `G_generic` | `s2_900` / `with_g` | 0.0893 | 0.1665 | 0.3790 | 0.4522 | 0.4639 | 0.4803 | 2/5 | 0/5 |
| `G_generic` | `s2_2200` / `outcome` | 0.1076 | 0.1595 | 0.2901 | 0.4725 | 0.5786 | 0.6554 | 4/5 | 0/5 |
| `G_generic` | `s2_2200` / `with_g` | 0.0901 | 0.1766 | 0.6269 | 0.9408 | 0.9637 | 0.9712 | 5/5 | 5/5 |

### 2. Direct Observations: All 15 Raw Seeds (`B = 1024`)

| Group | Seed | `s2_900` `outcome` | `s2_900` `with_g` | `s2_2200` `outcome` | `s2_2200` `with_g` |
|---|---:|---:|---:|---:|---:|
| `G_full` | 42 | 0.1228 | 0.8480 | 0.4776 | 0.9981 |
| `G_full` | 43 | 0.0916 | 0.8480 | 0.3782 | 1.0000 |
| `G_full` | 44 | 0.0916 | 0.8889 | 0.4055 | 1.0000 |
| `G_full` | 45 | 0.1072 | 0.8441 | 0.3333 | 1.0000 |
| `G_full` | 46 | 0.1131 | 0.9142 | 0.3957 | 1.0000 |
| `G_ablated` | 42 | 0.1404 | 0.4854 | 0.2904 | 0.9825 |
| `G_ablated` | 43 | 0.1442 | 0.4776 | 0.3041 | 0.9630 |
| `G_ablated` | 44 | 0.1287 | 0.4678 | 0.3431 | 0.9708 |
| `G_ablated` | 45 | 0.1053 | 0.4250 | 0.2729 | 0.9630 |
| `G_ablated` | 46 | 0.1365 | 0.4074 | 0.2573 | 0.9610 |
| `G_generic` | 42 | 0.1657 | 0.5127 | 0.6569 | 1.0000 |
| `G_generic` | 43 | 0.2807 | 0.5984 | 0.8967 | 0.9981 |
| `G_generic` | 44 | 0.1988 | 0.4659 | 0.7271 | 0.9727 |
| `G_generic` | 45 | 0.1891 | 0.4756 | 0.4444 | 0.9708 |
| `G_generic` | 46 | 0.1248 | 0.3489 | 0.5517 | 0.9142 |

### 3. Direct Observations: All 12 Exact Two-Sided Permutation Tests (`B = 1024`)

| Metric | Comparison | Mean A | Mean B | Diff (A−B) | Exact perm `p` |
|---|---|---:|---:|---:|---:|
| `s2_900` `min_outcome` | `G_full` vs `G_ablated` | 0.1053 | 0.1310 | -0.0258 | 0.03968 |
| `s2_900` `min_outcome` | `G_full` vs `G_generic` | 0.1053 | 0.1918 | -0.0866 | 0.00794 |
| `s2_900` `min_outcome` | `G_ablated` vs `G_generic` | 0.1310 | 0.1918 | -0.0608 | 0.03968 |
| `s2_900` `min_with_g` | `G_full` vs `G_ablated` | 0.8686 | 0.4526 | +0.4160 | 0.00794 |
| `s2_900` `min_with_g` | `G_full` vs `G_generic` | 0.8686 | 0.4803 | +0.3883 | 0.00794 |
| `s2_900` `min_with_g` | `G_ablated` vs `G_generic` | 0.4526 | 0.4803 | -0.0277 | 0.57937 |
| `s2_2200` `min_outcome` | `G_full` vs `G_ablated` | 0.3981 | 0.2936 | +0.1045 | 0.01587 |
| `s2_2200` `min_outcome` | `G_full` vs `G_generic` | 0.3981 | 0.6554 | -0.2573 | 0.01587 |
| `s2_2200` `min_outcome` | `G_ablated` vs `G_generic` | 0.2936 | 0.6554 | -0.3618 | 0.00794 |
| `s2_2200` `min_with_g` | `G_full` vs `G_ablated` | 0.9996 | 0.9681 | +0.0316 | 0.00794 |
| `s2_2200` `min_with_g` | `G_full` vs `G_generic` | 0.9996 | 0.9712 | +0.0285 | 0.08730 |
| `s2_2200` `min_with_g` | `G_ablated` vs `G_generic` | 0.9681 | 0.9712 | -0.0031 | 0.92063 |

### 4. Separation of Direct Observations, Provenance Judgments, and Capability-Limit Inferences

- **Direct observations**: Raising Stage-2 table coverage (`900 → 2,200`) lifts every group sharply off the outcome-only floor (`min_outcome@1024`), yet produces a stark **double dissociation**:
  - Under outcome-only `min_outcome@1024`, **`G_generic` ranks first at both coverages** (`0.1918` at `s2_900`; `0.6554` at `s2_2200`, outperforming `G_full` by **`+25.73 pp, p = 0.01587`** and `G_ablated` by **`+36.18 pp, p = 0.00794`**). `G_full` exceeds `G_ablated` at `s2_2200` (`+10.45 pp, p = 0.01587`), yet trails it slightly at low coverage `s2_900` (`-2.58 pp, p = 0.03968`).
  - Under explicit `min_with_g@1024`, the ranking inverts completely: **`G_full` crushes both controls at `s2_900`** (`0.8686` vs `0.4526` / `0.4803`, `+41.60 / +38.83 pp`, both `p = 0.00794`), and hits `>=90%` by step `128` on `5/5` seeds at `s2_2200` (final `0.9996`).
- **Provenance judgments**: This exposes a critical **control-group warning**: **without inspecting `G_generic`**, observing `G_full > G_ablated` at `s2_2200` (`0.3981` vs `0.2936, +10.45 pp, p = 0.01587`) could easily be misattributed to "complete tool principles driving autonomous discovery." In reality, `G_generic`'s Stage-1 target `(x1 + x2 + x3) mod 17` lacked `g` yet injected the exact **tail operator `+ x3 mod 17`** shared with `(g(x1,x2) + x3) mod 17`. Conversely, once `min_with_g` removes the bottleneck of discovering `g`, `G_full`'s true advantage—already encoding the correct intermediate `g` cleanly—dominates immediately (`+38.83–41.60 pp`).
- **Capability-limit inferences**: In small controlled mod-`17` arithmetic (`4,913` triples), escaping the outcome-only floor depends strongly on both **data coverage (`18.3% → 44.8%`)** and **specific surface-operator overlap**. This experiment does **not** prove cross-operator abstract rule transfer for `G_full`, nor does it extrapolate directly to frontier LLMs with broad pretraining priors.

## Uncertainties

1. **`G_generic`'s tail-operator overlap is both a finding and a confound**: Originally designed as a tool-free generic baseline, `G_generic` held no `+ x3` advantage on the multiplicative rules of `framework-next-discovery`; switching to additive `(g + x3) mod 17` revealed how surface-operator overlap can overwhelm an accurate tool-intermediate prior. Fully orthogonalizing tail-operator overlap from tool-intermediate reuse requires an unrelated fourth baseline (e.g., random lookup) and a mirrored multiplicative/subtractive novel rule.
2. **High seed variance in `G_generic`**: At `s2_2200` `min_outcome@1024`, `G_generic` spans `[0.4444, 0.8967]` (`std = 0.1722`), indicating seed sensitivity when rewiring the `+ x3` prior onto `g(x1,x2)`.
3. **No hidden-state probing during `min_outcome`**: The script measured only output `y_min` accuracy; without probing hidden states for `g`, we cannot verify whether `G_full`'s `0.3981` routes through `g` or relies on memorized surface combinations.
4. **Scale and domain limit**: All results come from `340k`-parameter causal Transformers on synthetic mod-`17` arithmetic.

## Open problems

1. **Orthogonal operator controls**: At matched `s2_2200` coverage, add a fourth random-lookup Stage-1 baseline `G_rand` and test non-overlapping novel tails such as `(g(x1,x2) - x3) mod 17` or `(g(x1,x2) * (x3+1)) mod 17` to separate tail-operator overlap cleanly from intermediate-tool reuse.
2. **Fine-grained coverage sweep**: Sweep `[900, 1200, 1500, 1800, 2200]` to pinpoint each prior regime's exact critical data fraction for leaving the outcome-only floor.
3. **Frontier-LLM replication**: As outlined in [frontier-llm-blind-replication](frontier-llm-blind-replication.md), port the "operator overlap vs. abstract principle transfer" double dissociation into zero-shot/few-shot blind frontier-LLM tests.
