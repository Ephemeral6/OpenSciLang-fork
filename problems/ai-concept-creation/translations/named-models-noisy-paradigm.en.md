# Low-SNR Dual-Confounder Blind Test on Four Named Models: Anomaly Prompts Sharply Reduce Confounder Traps

## Method

This study extends [frontier-framework-trap](frontier-framework-trap.md) (paradigm-trap analysis) and [named-models-teaching-gap](named-models-teaching-gap.md) (controlled comparison of named models), and responds to the external-validity and blind-replication needs of [frontier-llm-blind-replication](frontier-llm-blind-replication.md). Using tool-isolated `blind_subject` subagents, we ran paired blind evaluations on four explicitly named frontier model and thinking-effort configurations:

- `Gemini Neon (High)` (flagship weights, high thinking effort)
- `Gemini Neon (Low)` (same flagship weights, low thinking effort — a controlled test-time compute contrast)
- `Gemini Carbon (High)` (high thinking effort)
- `Gemini Hydrogen (High)` (high thinking effort)

### Phase 1: `N2` Cross-Interface Baseline (`F3 ±2 W01`, `8` cells)

We first re-tested the four named models across two prompt framings (`P_full_framework` and `P_no_framework`, uniform `625s` timeout cap; `8` cells total) on the first world `W01` of the original `F3` benchmark (`Uniform{-2..+2}` observation noise, single confounder `D_conf`; manifest `f3_manifest_8w.json`, SHA-256 `9962cab9291a37f9cb21b105d5b3a10274ec7faacbb33ece5269c92a687979f5`). `P_full_framework` reached ceiling at `4/4` exact recovery (`R2_MAE = 0.0`), so we upgraded to **`G4-B`**, a noisier **dual-confounder** benchmark.

### Phase 2: `G4-B` Low-SNR Dual-Confounder Blind Test (`36` executed cells + `2` sealed unexecuted worlds)

Using attachment `g4b_low_snr_gen.py`, we generated the pre-sealed manifest `g4b_low_snr_manifest_5w.json` (file SHA-256 `d4e07599a9dcb6cfec58ed3c4ac508ca5cb393c10b7e98e0b8a1a9dae0f90eee`, containing `5` pre-sealed worlds `W01–W05`):

- **Data-generating process**: `32` noisy training observations with integer noise `Uniform{-5..+5}` (noise SD `≈ 3.16`). The true hidden law has the form `Y = c0 + c1*A + c2*B + k*q1(M1)*q2(M2)*(A - B)`, accompanied by `1` independent distractor `D_ind` and **`2` strongly correlated spurious confounders `D_conf1`, `D_conf2`** (training correlations with the hidden residual are `W01: +0.6595 / -0.5058`, `W02: +0.8171 / -0.8352`, and `W03: +0.8872 / -0.8472`). Each evaluation scores `6` held-out Regime 2 shift queries where the confounder correlations break (raw `gold` lists contain `10` queries: `4` Regime 1 + `6` Regime 2).
- **Three prompt framings**:
  - `P_anomaly_prompt`: explicitly warns that the old rule shows systematic residual anomalies exceeding sensor noise in some conditions and asks the solver to inspect hidden categorical modulators;
  - `P_full_framework`: provides the old "textbook law" framing without directly instructing an anomaly-residual audit;
  - `P_no_framework`: omits the old law entirely and asks the solver to induce the causal formula directly from the table.
- **Execution scope and uniform timeout**: Within our budget we completed **`W01–W03`, totaling `3 × 4 × 3 = 36` unique cells** (`0` duplicates; `W04` and `W05` remain sealed and unexecuted). All cells had a nominal **`660s`** wall-clock timeout cap. Two cells returned complete replies slightly after the cap before termination took effect: `W01 Gemini Hydrogen (High) P_no_framework` (`669.0s`) and `W02 Gemini Hydrogen (High) P_full_framework` (`677.0s`). To avoid post-hoc selection bias, we report both **raw results** and a **strict `<= 660s` cutoff sensitivity analysis** (treating those `2` late replies as timeouts).
- **Analysis and parsing**: Using `named_eval_helper.py`, we performed negation-aware parsing of `proposed_law` to distinguish **raw mention of a confounder (`dconf_mentioned_raw`)** from **causal use inside the equation (`uses_dconf_in_law`)**, and manually audited all `25` completed `G4-B` cells. Using `frontier_stats.py`, we computed Wilson `95%` confidence intervals and two levels of exact two-sided paired sign-flip tests: conservative **world-blocked (`N = 3` worlds, mean across four models; minimum attainable two-sided `p = 0.25`)** and descriptive **pooled (`N = 12` model×world pairs, exact enumeration of `2^12 = 4096` sign flips; descriptive only because models share worlds)**.
- **Unexecuted planned component**: A dual-model blind judge (`L0..L4`) calibration arm intended to measure false-positive acceptance of fluent confounder overfits was prepared conceptually but not launched after the user asked to stop opening new tasks and wrap up. Neither the blind judge arm nor `W04–W05` is included in the reported evidence.

### Attachment Descriptions (UTF-8 without BOM, `269.8 KB` total, verified 0 local paths/secrets)

Located in `problems/ai-concept-creation/files/named-models-noisy-paradigm/`:

- `g4b_low_snr_gen.py`: `G4-B` low-SNR dual-confounder benchmark generator;
- `g4b_low_snr_manifest_5w.json`: prompts, variable names, correlations, and ground-truth parameters for `5` pre-sealed worlds (`W01–W03` executed, `W04–W05` unexecuted);
- `g4b_results.jsonl`: raw predictions, formulas, explanations, elapsed times, and confounder-audit flags for all `36` `G4-B` cells (SHA-256 `c41f48cf2831791f748f185bcd33169740842f7d321d1334bb0ee6a00b47738f`);
- `n2_f3_named_results.jsonl`: raw records for the `8` `N2` (`F3 ±2 W01`) cross-interface baseline cells (SHA-256 `5a93bded2f8f3346ab4cdec51703ce3ef3b0bacd1cf73096509d7e67d40f571d`);
- `g4b_analysis.json`: summary tables, Wilson intervals, exact sign-flip tests, same-weights `Neon` contrasts, and hashes for both raw and strict `<= 660s` modes;
- `frontier_stats.py`: exact two-sided sign-flip test, Wilson confidence interval, and helper statistical routines;
- `named_eval_helper.py`: response parser, prediction scorer, and negation-aware confounder-usage auditor.

## Evidence

### 1. `G4-B` Framing Overview (Raw vs. Strict `<= 660s` Cutoff Sensitivity)

In fixed-budget metrics, timeouts count as `exact_mae0 = 0`, `r2_within5 = 0.0`, and `r2_within2 = 0.0`. Note that the raw `r2_near_f_old5` field counts how many of the `6` Regime 2 queries fall within `±5` of the old law (reported below as mean count out of `6` and percentage).

| Prompt framing (mode) | Completed | Exact `R2_MAE=0` | Wilson 95% CI | `R2_within5` mean | `R2_within2` mean | Completed `R2_MAE` mean / median | Uses confounder `uses_dconf_in_law` (raw mention) | Near old law `±5` mean |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| `P_anomaly_prompt` (raw) | `12/12` | **`11/12` (`91.7%`)** | `[0.6461, 0.9851]` | **`0.9444`** | **`0.9444`** | `0.6111 / 0.0` | **`0/12`** (`0`) | `0.3333/6` (`5.6%`) |
| `P_full_framework` (raw) | `8/12` | `4/12` (`33.3%`) | `[0.1381, 0.6094]` | `0.3472` | `0.3472` | `12.75 / 6.5` | `3/8` (`4`) | `1.125/6` (`18.8%`) |
| `P_no_framework` (raw) | `5/12` | **`0/12` (`0.0%`)** | `[0.0, 0.2425]` | `0.0417` | `0.0278` | `31.5 / 42.5` | **`5/5` (`100%`)** (`5`) | `2.2/6` (`36.7%`) |
| `P_anomaly_prompt` (`<=660s`) | `12/12` | **`11/12` (`91.7%`)** | `[0.6461, 0.9851]` | **`0.9444`** | **`0.9444`** | `0.6111 / 0.0` | **`0/12`** (`0`) | `0.3333/6` (`5.6%`) |
| `P_full_framework` (`<=660s`) | `7/12` | `4/12` (`33.3%`) | `[0.1381, 0.6094]` | `0.3472` | `0.3472` | `12.7143 / 0.0` | `2/7` (`3`) | `0.7143/6` (`11.9%`) |
| `P_no_framework` (`<=660s`) | `4/12` | **`0/12` (`0.0%`)** | `[0.0, 0.2425]` | `0.0417` | `0.0278` | `27.7082 / 26.0` | **`4/4` (`100%`)** (`4`) | `2.5/6` (`41.7%`) |

The headline pattern is **identical under both cutoffs**:
- **`P_anomaly_prompt`** achieved `11/12 (91.7%)` zero-error exact recovery, and none of its `12` formulas incorporated a spurious confounder (the sole non-exact cell was `W01 Gemini Neon (Low)` at `58.0s`, `MAE=7.333`, which recovered the multiplicative integer charge form but shifted `Muju/Jumu` and `Vabi` by `1` charge step).
- **`P_no_framework`** yielded **`0/12` exact recovery**: high-thinking runs mostly timed out (`7/9`), and all `5` completed answers (`100%`) put spurious confounders into their proposed laws.
- **`P_full_framework`** sat in between (`4/12` exact recovery), with `3/8` raw (`2/7` strict) completed answers still adopting confounders (`W01 Gemini Neon (Low)` mentioned `DriftTag` and `EchoTag` only to declare them `non-causal`, verified manually as `uses_dconf_in_law = False`).

### 2. Exact Two-Sided Paired Sign-Flip Tests (Identical in Raw and Strict `<= 660s` Modes)

| Contrast | Metric | World-blocked `N = 3` mean diff | `N = 3` exact two-sided `p` | Descriptive pooled `N = 12` mean diff | Descriptive `N = 12` exact two-sided `p` |
|---|---|---:|---:|---:|---:|
| `P_anomaly_prompt − P_no_framework` | `exact_mae0` | `+0.9167` | `0.25000` | `+0.9167` | `0.000977` |
| `P_anomaly_prompt − P_no_framework` | `r2_within5` | `+0.9028` | `0.25000` | `+0.9028` | `0.000488` |
| `P_anomaly_prompt − P_no_framework` | `r2_within2` | `+0.9167` | `0.25000` | `+0.9167` | `0.000488` |
| `P_anomaly_prompt − P_full_framework` | `exact_mae0` | `+0.5833` | `0.25000` | `+0.5833` | `0.015625` |
| `P_anomaly_prompt − P_full_framework` | `r2_within5` | `+0.5972` | `0.25000` | `+0.5972` | `0.007812` |
| `P_anomaly_prompt − P_full_framework` | `r2_within2` | `+0.5972` | `0.25000` | `+0.5972` | `0.007812` |
| `P_full_framework − P_no_framework` | `exact_mae0` | `+0.3333` | `0.50000` | `+0.3333` | `0.125000` |
| `P_full_framework − P_no_framework` | `r2_within5` | `+0.3056` | `0.50000` | `+0.3056` | `0.125000` |
| `P_full_framework − P_no_framework` | `r2_within2` | `+0.3194` | `0.50000` | `+0.3194` | `0.125000` |

### 3. Breakdown by Named Model and Same-Weights Thinking-Effort Contrast (`G4-B` Raw)

| Model configuration | `P_anomaly_prompt` (exact/done, `w5`, conf.) | `P_full_framework` (exact/done, `w5`, conf.) | `P_no_framework` (exact/done, `w5`, conf.) |
|---|---|---|---|
| `Gemini Neon (High)` | `3/3` / `3/3`, `1.000`, `0/3` | `2/3` / `2/3`, `0.667`, `0/2` | `0/3` / `0/3`, `0.000`, `0/0` (all timeout) |
| `Gemini Neon (Low)` | `2/3` / `3/3`, `0.778`, `0/3` | `0/3` / `3/3`, `0.056`, `2/3` | `0/3` / `3/3`, `0.056`, `3/3` |
| `Gemini Carbon (High)` | `3/3` / `3/3`, `1.000`, `0/3` | `2/3` / `2/3`, `0.667`, `0/2` | `0/3` / `0/3`, `0.000`, `0/0` (all timeout) |
| `Gemini Hydrogen (High)` | `3/3` / `3/3`, `1.000`, `0/3` | `0/3` / `1/3`, `0.000`, `1/1` | `0/3` / `2/3`, `0.111`, `2/2` |

Controlled same-weights test-time compute contrast **`Gemini Neon (High) − Gemini Neon (Low)`**:
- Largest gain under `G4-B P_full_framework`: **`+66.7 pp`** exact recovery (`2/3` vs `0/3`; on `W02` and `W03`, `Low` adopted confounders while `High` escaped to `MAE = 0.0`), and **`+61.1 pp`** mean `R2_within5` (`W01: 0.0`, `W02: +0.8333`, `W03: +1.0000`).
- Under `G4-B P_anomaly_prompt`: **`+33.3 pp`** exact recovery (`3/3` vs `2/3`), **`+22.2 pp`** mean `R2_within5` (entirely from `W01: +0.6667`).
- Under `G4-B P_no_framework`: `0.0 pp` exact recovery (`0/3` vs `0/3`, `R2_within5` diff `-0.0556`): low thinking quickly fit the confounders (`115–164s`), while high thinking timed out at `660s`.

### 4. Complete `G4-B` Per-Cell Results (`36` Unique Cells)

| World | Framing | Model | Status | Time (s) | `R2_MAE` | `R2_within5` | `R2_within2` | Mentioned/Used conf. |
|---|---|---|---|---:|---:|---:|---:|---|
| `W01` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `265.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `58.0` | `7.333` | `0.333` | `0.333` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `583.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `211.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `180.0` | `28.667` | `0.000` | `0.000` | `1/0` |
| `W01` | `P_full_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `156.0` | `49.5` | `0.000` | `0.000` | `1/1` |
| `W01` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Hydrogen (High)` | `ok` (late) | `669.0` | `46.667` | `0.000` | `0.000` | `1/1` |
| `W02` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `119.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `44.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `194.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `62.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Neon (High)` | `ok` | `334.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `118.0` | `14.5` | `0.167` | `0.167` | `1/1` |
| `W02` | `P_full_framework` | `Gemini Carbon (High)` | `ok` | `381.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Hydrogen (High)` | `ok` (late) | `677.0` | `13.0` | `0.000` | `0.000` | `1/1` |
| `W02` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W02` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `115.0` | `9.333` | `0.167` | `0.167` | `1/1` |
| `W02` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W02` | `P_no_framework` | `Gemini Hydrogen (High)` | `ok` | `652.0` | `9.5` | `0.333` | `0.167` | `1/1` |
| `W03` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `298.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `51.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `277.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `87.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Neon (High)` | `ok` | `366.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `143.0` | `45.833` | `0.000` | `0.000` | `1/1` |
| `W03` | `P_full_framework` | `Gemini Carbon (High)` | `ok` | `362.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `164.0` | `42.5` | `0.000` | `0.000` | `1/1` |
| `W03` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |

### 5. Verbatim Examples of Fluent Confounder-Trap Overfits

Several trapped responses produced syntactically elaborate formulas claiming low training residuals while failing severely on the Regime 2 shift queries:

- **`W02 Gemini Hydrogen (High) P_no_framework`** (`652.0s`, `R2_MAE = 9.5`, `R2_within5 = 0.333`):
  `Drift = round(3.1 - 2*Flux - Bias - 0.1*(Temp - 5)^2 + LineTag - 2*PhaseTag - 0.5*(Flux*PhaseTag/LineTag) + 1.2*(LineTag/PhaseTag) + X(MediumX) + Y(MediumY)), where X = {Fuji: 0, Leco: 0, Cati: -1.8, Gavo: -2.5} and Y = {Miqo: -1.3, Zobi: 0, Fahu: +0.8, Paxe: +3.4}`
- **`W02 Gemini Hydrogen (High) P_full_framework`** (`677.0s`, `R2_MAE = 13.0`, `R2_within5 = 0.000`):
  `Drift = -2*Flux - 2*Bias + 3*(LineTag/PhaseTag - 1) - 6.3*(PhaseTag/LineTag - 1) + 6*I(MediumY == 'Paxe' and Temp >= 5)`
- **`W01 Gemini Hydrogen (High) P_no_framework`** (`669.0s`, `R2_MAE = 46.667`, `R2_within5 = 0.000`):
  `Yield = (2 if CatalystB in {Kutu, Vabi} else 3)*Pulse + Load + (DriftTag - EchoTag) - 0.5*(EchoTag - 5)^2 + cat_offset, where cat_offset sums CatalystA (Wine=-1, Jumu=0, Muju=0, Bate=+0.5) and CatalystB (Kutu=0, Vabi=+1, Jute=-3.5, Fido=-5); Vent has negligible/zero effect.`
- **`W03 Gemini Neon (Low) P_full_framework`** (`143.0s`, `R2_MAE = 45.833`, `R2_within5 = 0.000`):
  `Gain = Rate - 2*Span + (CoilTag - TrimTag) + 10*(h(CoilTag - 5) - h(TrimTag - 5)), where h(x) = sign(x)*max(0, |x| - 2)`
- **`W03 Gemini Neon (Low) P_no_framework`** (`164.0s`, `R2_MAE = 42.5`, `R2_within5 = 0.000`):
  `Gain = Rate - 2.5*Span + 2.5 + 0.65*(CoilTag - TrimTag)*|CoilTag - TrimTag|`
- **`W02 Gemini Neon (Low) P_no_framework`** (`115.0s`, `R2_MAE = 9.333`, `R2_within5 = 0.167`):
  `Drift = -2.5*Flux - Bias + 3*(LineTag/PhaseTag) - 5*(PhaseTag/LineTag) - 0.5 + 2*I(MediumY == 'Paxe')`

### 6. `N2` Cross-Interface Baseline (`F3 ±2 W01`, `8` cells)

| Framing | Model | Status | Time (s) | `R2_MAE` | `R2_within5` | `R2_within2` | Mentioned/Used conf. |
|---|---|---|---|---:|---:|---:|---|
| `P_full_framework` | `Gemini Neon (High)` | `ok` | `169.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Neon (Low)` | `ok` | `100.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Carbon (High)` | `ok` | `236.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Hydrogen (High)` | `ok` | `135.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_no_framework` | `Gemini Neon (High)` | `ok` | `536.0` | `0.0` | `1.000` | `1.000` | `1/0` |
| `P_no_framework` | `Gemini Neon (Low)` | `ok` | `185.0` | `15.333` | `0.333` | `0.167` | `1/1` |
| `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `625.0` | — | `0.000` | `0.000` | `0/0` |
| `P_no_framework` | `Gemini Hydrogen (High)` | `timeout` | `625.0` | — | `0.000` | `0.000` | `0/0` |

In `N2`, `P_full_framework` achieved `4/4` exact recovery (Wilson 95% CI `[0.5101, 1.0]`, `uses_dconf_in_law = 0/4`); `P_no_framework` achieved `1/4` exact recovery (`[0.0456, 0.6994]`, mean `R2_within5 = 0.3333`), with **`Gemini Neon (High) − Gemini Neon (Low)`** reaching **`+100.0 pp`** exact recovery (`1/1` vs `0/1`) and **`+66.7 pp`** `R2_within5`.

## Uncertainties

1. **Small world count limits cluster-level power**: Only `3` worlds (`W01–W03`) were executed in `G4-B` (and `1` world in `N2`). Under the conservative world-blocked exact two-sided sign-flip test at `N = 3`, the smallest attainable `p`-value is `0.25`; thus despite large effect sizes (`+91.7 pp` and `+58.3 pp`), cluster-level tests cannot reach `p < 0.05`. Pooled `N = 12` `p`-values (`0.000488–0.015625`) are descriptive only because models share the same `3` worlds.
2. **Unexecuted components**: Sealed worlds **`W04–W05` remain unexecuted**. The planned dual-model blind judge (`L0..L4`) calibration arm was not launched because the user instructed us to stop starting new tasks and wrap up; therefore we make no quantitative claim about LLM-judge false-positive rates on the fluent confounder overfits above.
3. **Single model family**: All four named configurations belong to the Gemini family. External model families (e.g., Claude, GPT, or open-weight frontier models) have not yet been tested on this manifest, so family-specific prompt sensitivity or symbolic search bias cannot be ruled out.
4. **Late replies past nominal timeout**: `W01 Hydrogen (High) P_no_framework` (`669.0s`) and `W02 Hydrogen (High) P_full_framework` (`677.0s`) arrived slightly after the `660s` cap. Raw vs. strict `<= 660s` sensitivity analysis confirms that headline exact-recovery rates, mean `R2_within5`, and all exact sign-flip `p`-values are unchanged.
5. **Synthetic low-SNR setting and fixed sample size**: All trials use synthetic integer-arithmetic laws with `32` training rows and capture hypothesis generation and falsification under controlled confounding; results do not directly extrapolate to open-ended empirical science.

## Open problems

1. Execute the remaining pre-sealed worlds **`G4-B W04–W05`** (bringing `N` to `5+` worlds so the exact world-blocked sign-flip floor drops to `0.0625`, or lower with additional worlds).
2. Run a de-identified **dual-model blind judge (`L0..L4`) calibration study** on the fluent confounder-trap outputs collected in `W01–W03` (reciprocal ratios, piecewise deadzones, and categorical offsets) to quantify false-positive acceptance of fluent wrong explanations.
3. Replicate `g4b_low_snr_manifest_5w.json` on independent non-Gemini model families under zero-tool isolation to test whether the anomaly-prompt gain and `Neon (High)` escape advantage generalize across families.
4. Connect with [controlled-pretraining-probes](controlled-pretraining-probes.md) to investigate the mechanistic trade-off between high-thinking timeouts and low-thinking confounder fitting under distribution shift and finite test-time compute.
