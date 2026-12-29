# Internal Fourier reorganization leads generalization jump by 400–3,200 steps across a flat-score plateau

## Method
This record directly answers Open Problem #2 of [indicator-counterexamples](indicator-counterexamples.md): observe a genuine neural representation phase transition during which the **existing-benchmark score sits strictly flat at `100.0%` (zero gain)**, and test whether internal spectral reorganization systematically precedes the held-out generalization jump (grokking) as a causally necessary mechanism.

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *Coincident surface-only hypothesis*: spectral concentration rises only simultaneously with validation accuracy (zero lead time), and zeroing top frequencies hurts validation accuracy comparably to zeroing random frequencies; (b) *Leading hidden-transition hypothesis*: while `train_acc` remains strictly flat at `1.000`, token embeddings collapse toward a sparse Fourier circle, `fourier_top5_frac >= 0.50` systematically precedes `val_acc >= 0.50`, and causally zeroing the top-5 DFT frequencies drops validation accuracy back to chance (`1/59 ≈ 0.017`) while zeroing 5 random frequencies leaves it nearly untouched.
2. **Known targets and information boundaries (topic requirement 2)**: Fully controlled mechanistic calibration with no external corpora or undisclosed pretraining history. The task is modular addition `(a + b) mod 59` (`59² = 3,481` pairs formatted as `[a, b, =]`). Each seed independently shuffles and splits pairs at `train_frac=0.50` into disjoint training (`1,740`) and held-out validation (`1,741`) sets. The model is a 1-layer bias-free causal ReLU Transformer without LayerNorm (`d_model=128, n_head=4`, explicit `F.scaled_dot_product_attention(..., is_causal=True)`) trained with `AdamW(lr=1e-3, wd=1.0, betas=(0.9, 0.98))`.
3. **Pre-registered settings, budget sensitivity, and stopping rule (topic requirement 3)**: Five independent seeds (`42..46`), logged every `100` steps for `train_acc`, `val_acc`, `fourier_top5_frac` (top-5 non-DC power fraction of the 1D real FFT along `tok_emb[:59]`), and `weight_l2`, followed by **causal frequency ablation** (zeroing top-5 frequencies vs. 5 random non-top frequencies).
   - **Main run (`P=59, train_frac=0.50, steps=13,000`)**: `576.15 s` on an `NVIDIA GeForce RTX 4050 Laptop GPU` (`PyTorch 2.5.1+cu121`, exit code `0`).
   - **Cutoff-sensitivity pilots (reported honestly)**: Two earlier runs quantified budget and fraction sensitivity — (i) `train_frac=0.35, steps=6,000` stopped inside memorization on all 3 executed seeds (`42..44`: `tr100=300/200/300`, `final_val=0.004/0.004/0.005`, `f50=None`) before being cancelled to shift to a grokking regime; (ii) `train_frac=0.50, steps=9,000` (`541.0 s`) caught the transition mid-flight (`2/5` passed `val95`: `42: 0.999, 45: 1.000`; `46: 0.855`; `43: 0.140, 44: 0.380`), motivating the uniform extension to `13,000` steps.
4. **Command**:
   `python -u grokking_zero_gain_phase.py --p 59 --train-frac 0.50 --steps 13000 --eval-every 100 --lr 0.001 --wd 1.0 --seeds 5 --out grok_5seed_13k.json`

## Evidence

### 1. Complete 5-seed results (`P=59, train_frac=0.50, steps=13,000`)

| Seed | Time (s) | `tr100` | `f50` | `val50` | `val95` | Flat plateau (`val95-tr100`) | Fourier lead (`val50-f50`) | `final_val` | `f5_final` | Top-5 drop | Rand-5 drop |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `42` | `119.57` | `300` | `6400` | `7000` | `7400` | **`7100`** | **`+600`** | `1.0000` | `0.9579` | **`0.9828`** | `0.0000` |
| `43` | `108.79` | `300` | `9400` | `12600` | `None` | `None` (right-censored) | **`+3200`** | `0.6686` | `0.7032` | **`0.6571`** | `0.0350` |
| `44` | `106.36` | `400` | `8400` | `9200` | `9800` | **`9400`** | **`+800`** | `1.0000` | `0.9483` | **`0.9862`** | `0.0000` |
| `45` | `119.67` | `400` | `5000` | `5400` | `5900` | **`5500`** | **`+400`** | `1.0000` | `0.9734` | **`0.9810`** | `0.0000` |
| `46` | `117.85` | `300` | `7800` | `8400` | `9400` | **`9100`** | **`+600`** | `1.0000` | `0.9297` | **`0.9845`** | `0.0000` |
| **Summary** | **`576.15`** | **`340.0`** | — | — | **`4/5`** | **`7775.0`** (4 seeds) | **`+1120.0`** (5/5 > 0) | **`0.9337`** | **`0.9025`** | **`0.9183`** | **`0.0070`** |

### 2. Milestone snapshots inside the flat-score plateau (from `grok_5seed_13k.json`)

| Seed | At `tr100` (`val / f5 / L2`) | At step `3,000` (`tr / val / f5 / L2`) | At `f50` (`tr / val / f5`) | At step `13,000` (`tr / val / f5 / L2`) |
|---:|---|---|---|---|
| `42` | `0.0023 / 0.1972 / 78.861` | `1.0 / 0.0092 / 0.2992 / 46.712` | `1.0 / 0.1827 / 0.5038` | `1.0 / 1.0000 / 0.9579 / 32.719` |
| `43` | `0.0115 / 0.2047 / 77.882` | `1.0 / 0.0356 / 0.3149 / 46.700` | `1.0 / 0.1522 / 0.5033` | `1.0 / 0.6686 / 0.7032 / 44.706` |
| `44` | `0.0040 / 0.1998 / 73.951` | `1.0 / 0.0080 / 0.2788 / 47.748` | `1.0 / 0.2062 / 0.5050` | `1.0 / 1.0000 / 0.9483 / 29.463` |
| `45` | `0.0172 / 0.2013 / 73.430` | `1.0 / 0.0718 / 0.3612 / 45.799` | `1.0 / 0.2728 / 0.5012` | `1.0 / 1.0000 / 0.9734 / 30.205` |
| `46` | `0.0011 / 0.1976 / 78.334` | `1.0 / 0.0178 / 0.2971 / 46.396` | `1.0 / 0.2809 / 0.5051` | `1.0 / 1.0000 / 0.9297 / 33.138` |

### 3. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. All 5 seeds reached `train_acc >= 0.999` by step `300–400` and stayed strictly at `1.000`; `4/5` jumped to `final_val = 1.000` after `5,500–9,400` flat-score steps (mean `7,775.0`), while seed `43` crossed `val50` at step `12,600` and ended at `0.6686`.
  2. By step `3,000`, `val_acc` remained at `0.0080–0.0718` across all 5 seeds, yet weight `L2` norm had already dropped from `73.4–78.9` to `45.8–47.7` and top-5 Fourier energy fraction had risen from `~0.20` to `0.2788–0.3612`.
  3. On **all `5/5` seeds**, `fourier_top5_frac >= 0.50` strictly preceded `val_acc >= 0.50` by `400–3,200` steps (mean `+1,120.0`; at `f50`, `val_acc` was still only `0.1522–0.2809`).
  4. **Causal ablation separated cleanly**: across the 4 seeds at `1.000`, zeroing top-5 frequencies dropped validation accuracy by `0.9810–0.9862` (to chance `0.0138–0.0190`, cf. `1/59 ≈ 0.0169`), while zeroing 5 random frequencies produced **`0.0000`** drop; even on partially converged seed `43`, top-5 ablation dropped accuracy by `0.6571` vs. `0.0350` random.
- **Provenance judgments**: With zero external knowledge or hints, the Fourier representation emerged spontaneously under strong weight decay (`wd=1.0`) during the flat-score plateau and was confirmed as causally necessary before external generalization peaked.
- **Capability-limit inferences**: **Monitoring only existing-benchmark scores (or stopping budgets prematurely, as in our `train_frac=0.35, steps=6,000` pilot) misclassifies systems on the eve of hidden representational reorganization as stalled failures.** While spectral order serves as a strong leading indicator in white-box systems, it is unobservable under pure black-box access (echoing [impossibility-minimal-conditions](impossibility-minimal-conditions.md) and [controlled-pretraining-probes](controlled-pretraining-probes.md)).

### 4. Attachments (`problems/ai-concept-creation/files/grokking-zero-gain-phase/`)
- `grokking_zero_gain_phase.py`: Explicit bias-free SDPA 1-layer ReLU Transformer script with 1D DFT tracking and causal frequency ablation.
- `grok_5seed_13k.json`: Complete 5-seed per-100-step trajectories, milestones, and ablation metrics.
- `grok_5seed_13k.log`: Full RTX 4050 stdout log (exit code `0`).

## Uncertainties
- **Seed `43` right-censoring**: Seed `43` reached `val_acc = 0.6686` with a `+3,200`-step Fourier lead by step `13,000` without crossing `val95`; it was not extended post hoc to avoid selective stopping.
- **Single task and white-box requirement**: Modular addition mod 59 is a highly symmetric algebraic task, and the spectral lead metric requires direct access to embedding weights; whether external black-box indicators exist for frontier LLMs or natural-language concept formation remains unverified.
- **Threshold `0.50` sensitivity**: `lead_f5` depends on fixed `fourier_top5_frac >= 0.50` and `val_acc >= 0.50` thresholds; alternative cutoffs shift exact lead counts without altering the internal-before-external ordering at step `3,000` or the `0.9183 vs. 0.0070` causal ablation split.

## Open problems
- Under **pure black-box** access (no reading `tok_emb`), test whether perturbation robustness, output entropy, or low-budget linear probes (cf. [probe-budget-twins](probe-budget-twins.md)) can detect the hidden phase transition around `f50` before `val_acc` surges.
- Repeat 5-seed flat-plateau measurements on non-abelian groups or modular polynomials and test whether the `weight_l2` inflection universally precedes `val_acc`.
