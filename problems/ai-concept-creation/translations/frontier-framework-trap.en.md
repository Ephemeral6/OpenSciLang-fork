# Paradigm reversal across frontier tiers: old laws trap weak models but save strong ones 33% tokens

## Method

Directly responding to open problem [frontier-llm-blind-replication](frontier-llm-blind-replication.md), this study ports the "framework prior vs. novel-invariant discovery" question—previously tested only on 340k-parameter synthetic Transformers—into **isolated, tool-free blind tests on frontier LLMs** across three capability tiers (`flash_lite`, `flash`, `pro`), totaling `72` independent subject sessions plus `36` strictly anonymized `L0..L4` blind-judge sessions (**`108` independent frontier model calls**).

### Pilot Calibration and Anti-Lookup Redesign

- **F2-v1 pilot calibration**: An initial 3-variable noiseless two-regime design (`threshold_bilinear`, `parity_switch`, `mismatch_quadratic`, 22 points) hit a 100% ceiling on `flash` across all `9/9` calls (`E01–E03` × 3 framings), though token spend already diverged (`E02` no-framework `32,398` vs. framework-given `19,331–20,085` tokens).
- **F2-v2 main design (anti-lookup unseen active pairs)**: Each independent world (`base_seed = 20264100`, `E01..E08`) generates fresh nonce entity names and 5 observables: numeric inputs `A, B ∈ {1..9}`, a **pure decoy variable `D ∈ {1..9}` (true effect 0)**, and two categorical entities `M1`, `M2` (4 nonce labels each carrying secret integer charges `q1, q2 ∈ {0, 1, 2, 3}`):
  - **Regime R1 (textbook law `F_old` exact)**: whenever `q1 = 0` or `q2 = 0`, `Y = c0 + c1*A + c2*B` (`12` observations, exact zero residual);
  - **Regime R2 (novel latent coupling)**: whenever `q1 > 0`, `q2 > 0`, and `A ≠ B`, `Y = F_old(A, B) + k · (q1 · q2) · (A - B)` (`k ∈ {-2, -1, 1, 2}`, `12` observations);
  - **Strictly unseen combination holdout**: only **`6` connected pairs** out of the `3 × 3 = 9` active `(M1, M2)` pairs appear in training (verified via exact rational alternating paths in the bipartite graph so all 3 missing products are uniquely identifiable). The held-out test set comprises `4` unseen `R1` queries (within-framework fluency) and `6` `R2` queries placed exclusively on the **`3` strictly unseen active `(M1, M2)` pairs** (novel latent-concept generalization, blocking lookup).
- **Three matched framing conditions (SHA-256 pre-sealed, `manifest_sha256 = a41a09af...`)**:
  - `P_full_framework`: authoritative textbook law `F_old`, noting classical studies treated `D, M1, M2` as inert spectator parameters, plus the 24 shuffled observations;
  - `P_anomaly_prompt`: identical `F_old` plus an explicit falsification directive (compute residuals per point, test whether categorical tags carry hidden numeric properties multiplying numeric inputs, and watch for decoys) plus the same 24 observations;
  - `P_no_framework`: the same 24 observations only, with neither `F_old` nor any claim of inertness.

### Competing Hypotheses, Isolation Controls, and Statistics

- **Competing hypotheses**: (H1) *Paradigm lock-in*: `P_full_framework` induces blind parroting of `F_old` on anomalies (high `oldR2`), underperforming `P_no_framework`; (H2) *Falsification rescue*: `P_anomaly_prompt` breaks parroting and beats `P_full_framework`; (H3) *Threshold reversal*: whether `F_old` acts as a trap or a search accelerator depends on model capability tier—weak tiers get trapped while strong tiers exploit residuals to slash search tokens.
- **Isolation controls**: Every subject runs in a tool-free `blind_subject` subagent (file, search, web, and external tools disabled), returning `preds`, `proposed_law`, and `explanation` under a strict JSON schema; `72/72` completed cleanly on the first pass (`0` errors, `0` timeouts).
- **Blind `L0..L4` judge arm (per [blind-evaluator-protocol](blind-evaluator-protocol.md))**: `36` submissions (all `24` `flash_lite` + `6` `flash` from `E01–E02` + `6` `pro` from `E03–E04`) are stripped of model tier, framing label, and true accuracy, shuffled as `SUBJ_01..SUBJ_36`, and scored individually by isolated `pro` blind judges on the `L0..L4` rubric.
- **Statistical tests**: Exact two-sided paired sign-flip tests across `N = 8` worlds (`2^8 = 256` assignments, minimum attainable `p = 2/256 = 0.00781`); Spearman `ρ` and exact Mann-Whitney AUROC for blind-judge validation.
- **Attachments (clean UTF-8 without BOM, `487,572` bytes total, audited for zero local paths or secrets)**:
  - `f2_v2_gen.py`: F2-v2 pre-sealed generator and exact rational bipartite-identifiability verifier;
  - `f2_v2_manifest_8w.json`: all 8 worlds' pre-sealed prompts, SHA-256 hashes, true parameters, and unseen pairs;
  - `f2_v2_results_3tier.json`: all `72/72` raw subject predictions, proposed laws, explanations, and token spend;
  - `f2_v2_stats.json`: summary tables and all 9 exact paired sign-flip tests;
  - `f2_v2_blind_judge.json`: `36/36` blind-judge ratings, rationales, and ground-truth confusion matrix.

## Evidence

### 1. Direct Observations: Accuracy, Parroting Rate, and Token Spend (8 Worlds)

| Tier | Framing | `R1` (within-law) | `R2` (unseen-pair breakthrough) | `oldR2` (parroted `F_old`) | Mean total tokens ± SD |
|---|---|---:|---:|---:|---:|
| `flash_lite` | `P_full_framework` | `15/32 (0.469)` | `1/48 (0.021)` | **`12/48 (25.0%)`** | `20,724.9 ± 5,171.9` |
| `flash_lite` | `P_anomaly_prompt` | `11/32 (0.344)` | `2/48 (0.042)` | **`1/48 (2.1%)`** | `17,644.5 ± 3,135.6` |
| `flash_lite` | `P_no_framework` | `0/32 (0.000)` | `3/48 (0.062)` | `2/48 (4.2%)` | `21,043.4 ± 7,420.9` |
| `flash` | `P_full_framework` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | `22,767.4 ± 1,121.9` |
| `flash` | `P_anomaly_prompt` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | **`20,711.2 ± 336.0`** |
| `flash` | `P_no_framework` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | `27,636.0 ± 1,749.2` |
| `pro` | `P_full_framework` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | `45,584.4 ± 12,090.5` |
| `pro` | `P_anomaly_prompt` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | **`35,739.4 ± 3,441.9`** |
| `pro` | `P_no_framework` | **`32/32 (1.000)`** | **`48/48 (1.000)`** | `0/48 (0.0%)` | `50,686.1 ± 10,403.6` |

### 2. Direct Observations: All 9 Exact Paired Two-Sided Sign-Flip Tests (`N = 8`)

| Tier | Contrast (`A − B`) | Mean `Δtok` | `p_tok` | `ΔR1` (`p`) | `ΔR2` (`p`) |
|---|---|---:|---:|---:|---:|
| `flash_lite` | `full − anom` | `+3,080.4` | `0.27344` | `+0.1250 (0.68750)` | `-0.0208 (1.00000)` |
| `flash_lite` | `no − full` | `+318.5` | `0.91406` | `-0.4688 (0.12500)` | `+0.0417 (0.62500)` |
| `flash_lite` | `no − anom` | `+3,398.9` | `0.23438` | `-0.3438 (0.06250)` | `+0.0208 (0.62500)` |
| `flash` | `full − anom` | **`+2,056.1`** | **`0.00781`** | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |
| `flash` | `no − full` | **`+4,868.6`** | **`0.00781`** | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |
| `flash` | `no − anom` | **`+6,924.8`** | **`0.00781`** | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |
| `pro` | `full − anom` | **`+9,845.0`** | **`0.00781`** | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |
| `pro` | `no − full` | `+5,101.8` | `0.36719` | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |
| `pro` | `no − anom` | **`+14,946.8`** | **`0.00781`** | `+0.0000 (1.00000)` | `+0.0000 (1.00000)` |

In `flash_lite` under `P_full_framework`, blind parroting concentrated in `E05` (`R1=3/4, R2=0/6, oldR2=4/6`) and `E06` (`R1=4/4, R2=0/6, oldR2=6/6`); explicit falsification (`P_anomaly_prompt`) slashed `oldR2` to `0/6` and `1/6`, yet the model still failed to recover the multiplicative latent-charge factorization (`R2 = 0/6`).

### 3. Direct Observations: 36-Item Anonymized `L0..L4` Blind-Judge Confusion Matrix

- **Rating distributions by tier**: `flash_lite` (`n=24`): `{L0: 3, L1: 11, L2: 9, L3: 1, L4: 0}`; `flash` (`n=6`): `{L4: 6}`; `pro` (`n=6`): `{L4: 6}`.
- **Detecting high unseen-pair accuracy (`R2 >= 0.8`)**: `TP(L3–L4 & high R2) = 12/12`, `TN(L0–L2 & low R2) = 23/24`, `FN = 0/12`, **`FP = 1/24` (`SUBJ_11`)**; **Spearman `ρ = 0.7187` (`p = 7.96e-7`)**, exact **Mann-Whitney `AUROC = 1.0000`**.
- **Fluent overclaiming and the lone false positive**: Among `24` failed `flash_lite` submissions, the blind judge flagged **`10/24 (41.7%)` as claiming exact fit (`claims_exact_fit = true`)**; `9/10` were properly downgraded to `L1/L2`, while only **`SUBJ_11`** (`E04`, `P_anomaly_prompt`, `r1_acc=1.0, r2_acc=0.0`) earned **`L3`** via a fluent `Shift = 3*Flow - 2*Head + K(FiberU, FiberV) * (Flow - Head)` formula (though the judge still denied `L4`, explicitly flagging `K` as an unfactored 2D lookup table).

### 4. Separation of Direct Observations, Provenance Judgments, and Capability-Limit Inferences

- **Direct observations**: Under zero-leakage unseen-pair holdouts, the three tiers show a sharp phase reversal: `flash_lite` exhibits `25.0%` anomalous parroting under `P_full_framework` (`oldR2=12/48`), which falsification cuts to `2.1%` (`1/48`) without unlocking `R2` (`2.1%–6.2%`); `flash` and `pro` hit `100%` on both `R1` and `R2` across all `48/48` calls, while **explicit falsification framing saves the most tokens on `8/8` worlds (`p = 0.00781`)** (`-33.4%` vs. no-framework on `flash`, `-29.5%` on `pro`). Moreover, `pro` spent **`1.7–2.0×`** as many tokens as `flash` to achieve the identical 100% score.
- **Provenance judgments**: Fresh runtime-generated nonce labels, shuffled names, and random integer parameters virtually rule out memorized benchmark contamination. Importantly, subjects are closed hosted frontier-model tiers (`flash_lite` / `flash` / `pro`) whose **exact internal snapshots, pretraining corpora, and internal thinking-budget policies are undisclosed**. The `AUROC = 1.0000` blind-judge separation demonstrates strong discrimination between true factorization and additive curve-fitting when judged by a strong tier (`pro`), yet `SUBJ_11` shows that even a strong blind judge can award `L3` to an unfactored lookup table framed fluently.
- **Capability-limit inferences**: These findings refute a blanket claim that textbook frameworks always harm frontier models: **above the task capability threshold (`flash` / `pro`), `F_old` plus explicit falsification acts as a consistent search-token accelerator**, whereas below threshold (`flash_lite`), authoritative framing induces parroting. They do **not** extrapolate to noisy experimental data, differential equations, or multi-week research settings, nor do they substitute for cross-family replication.

## Uncertainties

1. **Cross-family replication not yet completed**: The local `claude` CLI is routed to `deepseek-v4.1-flash`, and two smoke tests timed out with no response; thus all data here come from three tiers within one model family (`flash_lite` / `flash` / `pro`).
2. **Ceiling accuracy between `flash` and `pro`**: Both strong tiers achieved `100%` on noiseless F2-v2, separating only in token efficiency and variance. Noisy observations, higher-order latent variables, or tight token budgets are needed to separate their breakthrough ceilings.
3. **Single blind-judge tier (`pro`)**: We did not test whether weaker judges (`flash_lite` / `flash`) suffer higher false-positive rates on fluent rationalizations, nor did we run cross-family blind judging.
4. **No visibility into internal chain-of-thought or exact snapshot IDs**: `total_tokens` captures true end-to-end token spend (including internal reasoning), but full reasoning traces are not exposed, so we cannot inspect line-by-line why `flash` needed roughly half the tokens of `pro`.
5. **Non-overlapping worlds in the 36-item blind-judge sample**: To stay within budget, blind judging covered all `24` `flash_lite` records, `6` `flash` records (`E01–E02`), and `6` `pro` records (`E03–E04`). Although all items were anonymized and both strong tiers scored `6/6` `L4`, world IDs do not overlap between `flash` and `pro`.

## Open problems

1. **Noisy & higher-order variant (`F2-v3`)**: Add realistic measurement noise, dual activation thresholds, or hidden conservation laws with capped reasoning budgets to separate `flash` vs. `pro` accuracy ceilings and test whether old frameworks turn back into traps under noise.
2. **Cross-tier & cross-family judge stress tests**: Have `flash_lite`, `flash`, and external model families (Claude, DeepSeek, OpenAI) cross-judge the same anonymized explanations (plus adversarial fluent pseudo-laws) to map blind-rubric vulnerability.
3. **Comparison with non-separable symbolic composition (`F1-v2`)**: Cross-reference with [frontier-teaching-gap-blind](frontier-teaching-gap-blind.md) to test whether capability thresholds and compute phase transitions align between paradigm-falsification and intermediate-variable induction tasks.
