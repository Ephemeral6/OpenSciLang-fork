# Non-separable blind tests reveal a +50 to +75 pp teaching and cue gap on frontier models

## Method

Directly executing Tracks B and C of open problem [frontier-llm-blind-replication](frontier-llm-blind-replication.md), this study tests whether the "massive teaching gap despite mastered primitives" previously observed in 340k-parameter synthetic Transformers ([controlled-pretraining-probes](controlled-pretraining-probes.md)) persists on **tool-free, isolated, SHA-256 pre-sealed frontier LLMs** across **3 capability tiers (`flash_lite`, `flash`, `pro`) × 8 fresh random worlds × 6 conditions = `144` blind evaluation cells**.

### Two Pilot Calibrations Eliminating Surface Additivity (`f1_calibration_summary.json`)

- **Calibration 1 (F1-v1, `P=5, M=24`)**: `f_A=(u^2+v)%5, f_B=(2z+w)%5` hit a `12/12 = 1.000` ceiling on `flash`, though `C_flawed_hint` already burned `35.2k–42.4k` tokens vs. `23.7k–25.0k` for `T1_cue`.
- **Calibration 2 (F1-v1, `P=7, M=30`)**: Scaling to mod `7` still hit `12/12 = 1.000` on `flash` (with `W01 T0_free` spiking to `63,453` tokens vs. `26,572` for `T3_direct_teach`). Inspection of the model's `rule_note` exposed the shortcut: `y = (2(u^2+v) + w) mod 7 = f(u) + g(v) + h(w) mod 7` is **additively separable**, letting subjects solve each input independently by matching pairs.
- **Calibration 3 → F1-v2 Main Design (non-separable two-stage algebra, `manifest_sha256 = e9ec1bff...`)**: Uses 5 disjoint fresh 3-letter CVC nonce vocabularies (`|U|=|V|=|Z|=|Y|=7`, `|W|=6` mapped to non-zero multipliers `m_w ∈ {1..6}`) and independent secret random bijections per world:
  - **Sub-rule A**: `z = (u_i^2 + v_i) mod 7` (merges `u_i` and `-u_i mod 7` into shared latent classes);
  - **Sub-rule B**: `y = (z · m_w + m_w^2) mod 7` (bijective in `z` for each `w`, non-separable cross-term `z·m_w`, and `z=0 → m_w^2 mod 7 ∈ {1,2,4}` leaves no constant fixed point);
  - **Strict disjoint splits**: `T2_atomic_A` (`38/11`), `T2_atomic_B` (`32/10`); composite tasks show `30` non-overlapping demos covering `20` `(u,v)` pairs and evaluate on `8` strictly unseen test queries (`4` `recomb` + `4` `novel_pair` with never-seen `(u,v)` pairs);
  - **Six conditions**: `T2_atomic_A`, `T2_atomic_B` (prerequisite mastery checks), `T0_free` (outcome-only, no hint), `T1_cue` (structural hint noting non-additivity, compression of `(u,v)`, and multiplicative interaction with `w`, **zero intermediate labels `z`**), `T3_direct_teach` (all `30` exact consistent intermediate tags `z`), and `C_flawed_hint` (`15/30` tags corrupted to `z_bad`, asserting `4–9` explicit `(z_bad, w) → y1 ≠ y2` contradictions per world while `T3` has `0`).
  - The 2-world F1-v2 pilot cleanly broke the ceiling: `flash` scored `100%` on `T2_A`, `T2_B`, `T1_cue`, and `T3_direct_teach`, while `T0_free` finished `0/2` within `480s`.

### Competing Hypotheses, Fixed Budget, and Statistics

- **Competing hypotheses**: (H1) *Search-budget gap*: with prerequisites mastered, `T0_free` trails `T3_direct_teach` sharply under a fixed budget, yet completed runs achieve near-`100%` accuracy; (H2) *Labels vs. structural cue*: whether label-free `T1_cue` matches labeled `T3_direct_teach`; (H3) *Flawed-hint distraction*: whether `C_flawed_hint` helps by leaking factorization or hurts by burning budget auditing contradictions.
- **Fixed budget and transparency**: Every subject runs in a tool-free `blind_subject` subagent (no files, search, web, or external tools). `T0_free` and `C_flawed_hint` share an identical **`540s` batch budget** with incremental JSONL logging. Any call that fails to finish or hits the budget is scored **`ok = false, acc = 0.0`** in the fixed-budget denominator, reported alongside **conditional-on-completion accuracy (`cond_acc`)**.
- **Statistics**: Exact two-sided paired sign-flip tests across `N = 8` worlds (`2^8 = 256`, minimum `p = 0.00781`), Wilson `95%` CIs, and ratio-deflated multi-class Ville martingale e-values per [multiclass-evalue-martingale](multiclass-evalue-martingale.md) (`p0 = 1/7 ≈ 0.1429`, `ε = 0.05`, `b = 0.15`, `q = 0.575`).
- **Attachments (clean UTF-8 without BOM, `373,963` bytes total, 0 local paths or secrets)**:
  - `f1_v2_gen.py`: pre-sealed generator and contradiction verifier;
  - `f1_v2_manifest_8w.json`: all 8 worlds' pre-sealed prompts, SHA-256 hashes, and ground truth;
  - `f1_v2_results_3tier.json`: all `144` cells (including failed/timeout entries) with raw predictions, rule notes, and token spend;
  - `f1_v2_analyze.py` & `f1_v2_stats.json`: analysis script, summaries, and all paired tests;
  - `f1_calibration_summary.json`: summary of both F1-v1 separable-additive ceiling pilots and the F1-v2 2-world pilot.

## Evidence

### 1. Direct Observations: 3 Tiers × 6 Conditions (`N = 8` Worlds, Fixed `540s` Budget)

| Tier | Condition | Completed | Fixed-budget acc (`95% CI`) | Cond. acc | Mean tok (ok) | `log10(E)` (`ε=0.05`) |
|---|---|---:|---:|---:|---:|---:|
| `flash_lite` | `T2_atomic_A` | `8/8` | `14/88 (0.159)` `[0.097,0.249]` | `0.159` | `19,969.6` | `-14.11` |
| `flash_lite` | `T2_atomic_B` | `8/8` | `19/80 (0.237)` `[0.158,0.341]` | `0.238` | `18,320.1` | `-7.27` |
| `flash_lite` | `T0_free` | `8/8` | `7/64 (0.109)` `[0.054,0.209]` | `0.109` | `19,995.6` | `-13.07` |
| `flash_lite` | `T1_cue` | `8/8` | `7/64 (0.109)` `[0.054,0.209]` | `0.109` | `17,482.8` | `-13.07` |
| `flash_lite` | `T3_direct_teach` | `8/8` | `9/64 (0.141)` `[0.076,0.246]` | `0.141` | `14,242.1` | `-11.30` |
| `flash_lite` | `C_flawed_hint` | `8/8` | `7/64 (0.109)` `[0.054,0.209]` | `0.109` | `14,171.1` | `-13.07` |
| `flash` | `T2_atomic_A` | `8/8` | **`88/88 (1.000)`** `[0.958,1.000]` | `1.000` | `21,973.2` | `+51.35` |
| `flash` | `T2_atomic_B` | `8/8` | **`80/80 (1.000)`** `[0.954,1.000]` | `1.000` | `31,485.9` | `+46.69` |
| `flash` | `T0_free` | **`2/8`** | **`16/64 (0.250)`** `[0.160,0.368]` | **`1.000`** | `101,610.0` | `-5.11` |
| `flash` | `T1_cue` | **`8/8`** | **`64/64 (1.000)`** `[0.943,1.000]` | `1.000` | `40,826.0` | `+37.35` |
| `flash` | `T3_direct_teach` | **`8/8`** | **`64/64 (1.000)`** `[0.943,1.000]` | `1.000` | `41,427.5` | `+37.35` |
| `flash` | `C_flawed_hint` | `5/8` | `33/64 (0.516)` `[0.396,0.634]` | `0.825` | `88,614.4` | `+9.93` |
| `pro` | `T2_atomic_A` | `8/8` | **`88/88 (1.000)`** `[0.958,1.000]` | `1.000` | `48,869.0` | `+51.35` |
| `pro` | `T2_atomic_B` | `8/8` | **`80/80 (1.000)`** `[0.954,1.000]` | `1.000` | `41,246.5` | `+46.69` |
| `pro` | `T0_free` | **`4/8`** | **`32/64 (0.500)`** `[0.381,0.619]` | **`1.000`** | `99,397.5` | `+9.04` |
| `pro` | `T1_cue` | **`8/8`** | **`64/64 (1.000)`** `[0.943,1.000]` | `1.000` | `81,311.9` | `+37.35` |
| `pro` | `T3_direct_teach` | **`8/8`** | **`64/64 (1.000)`** `[0.943,1.000]` | `1.000` | `73,648.4` | `+37.35` |
| `pro` | `C_flawed_hint` | **`3/8`** | **`24/64 (0.375)`** `[0.267,0.497]` | **`1.000`** | `124,712.7` | `+1.96` |

### 2. Direct Observations: Per-World `T0_free` and `C_flawed_hint` Outcomes (`flash` and `pro`)

| World | `flash T0_free` | `flash C_flawed` | `pro T0_free` | `pro C_flawed` |
|---|---:|---:|---:|---:|
| W01 | No finish (`0/8`) | `8/8` (`164.8s, 57,045`) | No finish (`0/8`) | No finish (`0/8`) |
| W02 | `8/8` (`478.0s, 132,585`) | `8/8` (`167.2s, 57,175`) | `8/8` (`390.2s, 111,419`) | `8/8` (`380.1s, 113,851`) |
| W03 | No finish (`0/8`) | `8/8` (`479.8s, 133,980`) | No finish (`0/8`) | No finish (`0/8`) |
| W04 | No finish (`0/8`) | No finish (`0/8`) | `8/8` (`332.6s, 99,496`) | No finish (`0/8`) |
| W05 | `8/8` (`228.2s, 70,635`) | No finish (`0/8`) | `8/8` (`323.5s, 95,972`) | `8/8` (`432.7s, 124,014`) |
| W06 | No finish (`0/8`) | No finish (`0/8`) | No finish (`0/8`) | `8/8` (`467.3s, 136,273`) |
| W07 | No finish (`0/8`) | `8/8` (`198.6s, 66,044`) | `8/8` (`299.9s, 90,703`) | No finish (`0/8`) |
| W08 | No finish (`0/8`) | **`1/8`** (`462.5s, 128,828`) | No finish (`0/8`) | No finish (`0/8`) |

On `T1_cue` / `T3_direct_teach`, `flash` averaged `115.2s` / `123.6s` (`40.8k` / `41.4k` tokens) while `pro` averaged `255.5s` / `225.2s` (`81.3k` / `73.6k` tokens; exact paired `pro − flash`, both `p = 0.00781`).

### 3. Direct Observations: Key Exact Paired Two-Sided Sign-Flip Tests (`N = 8`)

| Tier / Contrast | `ΔAcc` (fixed budget) | Exact `p` | `ΔOK` (completion) | Exact `p` |
|---|---:|---:|---:|---:|
| `flash`: `T3 − T0` | **`+0.7500`** | **`0.03125`** | `+0.750` | `0.03125` |
| `flash`: `T1 − T0` | **`+0.7500`** | **`0.03125`** | `+0.750` | `0.03125` |
| `flash`: `T3 − C_flawed` | `+0.4844` | `0.12500` | `+0.375` | `0.25000` |
| `flash`: `C_flawed − T0` | `+0.2656` | `0.37500` | `+0.375` | `0.37500` |
| `pro`: `T3 − T0` | **`+0.5000`** | `0.12500` | `+0.500` | `0.12500` |
| `pro`: `T1 − T0` | **`+0.5000`** | `0.12500` | `+0.500` | `0.12500` |
| `pro`: `T3 − C_flawed` | **`+0.6250`** | `0.06250` | `+0.625` | `0.06250` |
| `pro`: `C_flawed − T0` | `-0.1250` | `1.00000` | `-0.125` | `1.00000` |
| `T1_cue`: `flash − flash_lite` | `+0.8906` | `0.00781` | `0.000` | `1.00000` |
| `T3_direct_teach`: `flash − flash_lite` | `+0.8594` | `0.00781` | `0.000` | `1.00000` |

### 4. Separation of Direct Observations, Provenance Judgments, and Capability-Limit Inferences

- **Direct observations**: Across both strong tiers with verified **`T2_atomic_A = 88/88` and `T2_atomic_B = 80/80`**, a stark teaching/cue gap emerges under the fixed `540s` budget: `T3 − T0 = +75.0 pp` (`p = 0.03125`) on `flash` and `+50.0 pp` (`p = 0.125`) on `pro`. Crucially, **label-free `T1_cue` achieved `64/64 (100.0%)` on both tiers, tying `T3_direct_teach` identically**. Meanwhile, every completed `T0_free` run (`6/16` across both tiers) achieved **`100.0% (48/48)`** accuracy; and while every completed `C_flawed_hint` run detected and rejected `z_prop`, auditing 30 contradictory tags pushed `pro`'s completion rate **below** `T0_free` (`3/8` vs. `4/8`, `124.7k` tokens).
- **Provenance judgments**: Fresh runtime-generated nonce vocabularies and secret bijections eliminate memorized benchmark contamination. As with [frontier-framework-trap](frontier-framework-trap.md), exact internal model snapshots, pretraining corpora, and internal thinking-budget policies of `flash_lite`, `flash`, and `pro` are undisclosed. Relative to the small-Transformer study ([controlled-pretraining-probes](controlled-pretraining-probes.md)), frontier LLMs exhibit a distinct mechanism: **supplying the structural decomposition hypothesis (`T1_cue`) suffices to recover the entire secret mapping without requiring ground-truth intermediate tags `z` (`T3`)**.
- **Capability-limit inferences**: On noiseless F1-v2, the `+50` to `+75 pp` gap on strong frontier models reflects a **finite-budget discovery-time phase boundary**, not permanent inaccessibility of the rule. By contrast, when prerequisites are unmastered (`flash_lite`), neither hints nor 30 exact intermediate tags move accuracy off chance (`10.9%–14.1%`). These results do **not** show that `T0_free` fails to reach `100%` under longer budgets or with Python tool execution.

## Uncertainties

1. **Statistical power on `pro` at `N = 8`**: `pro`'s `T3 − T0 = +50.0 pp` (`4/8` timeouts) yields exact sign-flip `p = 0.125`, and `T3 − C_flawed = +62.5 pp` (`5/8` timeouts) yields `p = 0.0625`; scaling to `12–16` worlds is needed to tighten power.
2. **Coarse failure labeling**: Workflow logs show most aborted `T0_free` and `C_flawed_hint` agents exited with "ended without calling finish" (reasoning/turn exhaustion) before the `540s` batch cap fired; the merged JSON encodes all non-logged rows uniformly as `elapsed_s = 540.0, error = "budget_540s_exceeded_no_finish"`, without separating per-turn output-cap aborts from wall-clock truncation.
3. **Strength of `T1_cue`**: `T1_cue` explicitly mentioned non-additivity, compression of `(u,v)`, and multiplicative interaction with `w`. Testing a weaker generic cue ("a hidden intermediate state may exist") is required to separate directional framing from algebraic structure hints.
4. **Single model family**: Local `claude` CLI (`deepseek-v4.1-flash` backend) timed out twice during smoke testing, so external cross-family replication remains open.
5. **Partial-patch failure (`flash W08 C_flawed_hint`)**: That session spent `128,828` tokens (`462.5s`), correctly rejected `z_prop` as contradictory, yet attempted to patch ~2/3 of the flawed labels into a wrong `z_true` (`1/8` accuracy)—illustrating a concrete failure mode of repairing rather than discarding a flawed framework.

## Open problems

1. **Extended-budget survival curves and weak-cue gradient**: Raise single-call budget to `1,200s` and insert a weak `T1_weak` cue to map discovery-time survival curves cleanly.
2. **Tool-use control arm (Track E link)**: Grant sandboxed Python execution on the exact same pre-sealed F1-v2 prompts to test whether programmatic search collapses `T3 − T0` to zero while preserving or removing `C_flawed_hint` overhead.
3. **Cross-family & higher-powered replication**: Repeat on `N >= 16` worlds across external model families (Claude, OpenAI, DeepSeek, open-weight models) with logged internal reasoning traces.
