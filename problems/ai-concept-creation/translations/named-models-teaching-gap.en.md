# Four Named Frontier Models on Non-Separable Symbolic Blind Tests: Prompting and Thinking-Effort Gaps

## Method

This study continues [frontier-teaching-gap-blind](frontier-teaching-gap-blind.md) (which previously used abstract tiers `flash_lite`, `flash`, and `pro`) and addresses the external-validity call in [frontier-llm-blind-replication](frontier-llm-blind-replication.md) by testing **four explicitly named frontier model and thinking-effort configurations** inside isolated, tool-free `blind_subject` subagents:

- `Gemini Neon (High)` (flagship weights, high thinking effort)
- `Gemini Neon (Low)` (same flagship weights, low thinking effort — a controlled test-time compute contrast)
- `Gemini Carbon (High)` (high thinking effort)
- `Gemini Hydrogen (High)` (high thinking effort)

### Phase 1: `N1` Cross-Harness Baseline (`F1-v2 P=7 W01`, `16` cells)

We first re-tested all four named configurations × four conditions (`T0_free`, `T1_cue`, `T3_direct_teach`, `C_flawed_hint`) on World `W01` of the original mod-`7` `F1-v2` benchmark to check the cross-harness difficulty floor. Three of the four models scored `32/32 (100%)` (only `Carbon (High)` timed out on `C_flawed_hint` at `790s`), so we escalated to the harder mod-`11` cubic-shift benchmark **`G4-A`**.

### Phase 2: `G4-A` Mod-`11` Non-Separable Symbolic Blind Test (`64` cells, pre-sealed manifest)

Using the attached `g4a_p11_gen.py`, we pre-sealed `g4a_p11_manifest_5w.json` (internal `manifest_sha256 = 96878253f46e37107247689ea59d0d9c078e3fb4dd90b5cfff07069f444bc411`, file SHA-256 `f37797075c6ab0238b31c98b36901c6bfba88965f8d91c85fc0fb3375568ea5b`):

- **Task rules**: `p = 11` (random-chance baseline `p0 = 1/11 ≈ 0.090909`), `n_w = 10` nonzero multipliers, `45` non-overlapping demonstration rows, and `8` strictly unseen test queries (`4` `recomb` + `4` `novel_pair` with unseen `(u,v)` pairs), using five disjoint meaningless 3-letter syllable vocabularies and fresh per-world random bijections:
  - Sub-rule A: `z = (u^2 + v) mod 11`
  - Sub-rule B: `y = (z · m_w + m_w^3) mod 11`
- **Four conditions**: `T0_free` (outcome-only, no hint), `T1_cue` (structural hint, no intermediate labels `z`), `T3_direct_teach` (all consistent intermediate labels `z`), and `C_flawed_hint` (corrupted `z` values introducing explicit contradictions).
- **Executed scope and uniform timeout cap**: Five worlds (`W01–W05`) were pre-sealed; under the session budget we executed **`W01–W04` (`4 × 4 × 4 = 64` unique cells)**, leaving `W05` sealed but unexecuted. Every cell used a uniform **`660s`** wall-clock timeout cap; timed-out cells are counted as `acc = 0.0` in the fixed-budget denominator alongside a separate **completed-only accuracy** column, with no cherry-picking or omission of failures.
- **Statistics**: Using `frontier_stats.py` and `named_eval_helper.py` (`--p0 0.09090909090909091`), we compute Wilson `95%` confidence intervals, ratio-deflated Ville martingale `log10(E)` values following [multiclass-evalue-martingale](multiclass-evalue-martingale.md), and two levels of exact two-sided sign-flip tests: conservative **world-blocked (`N = 4` worlds, averaged across 4 models; `p_min = 0.125`)** and descriptive **pooled (`N = 16` model×world pairs**, noting clustering across shared worlds).

### Attachments (UTF-8 without BOM, `164.7 KB` total, audited for 0 local paths/secrets)

Located in `problems/ai-concept-creation/files/named-models-teaching-gap/`:

- `g4a_p11_gen.py`: `G4-A` (`p = 11`) benchmark generator;
- `g4a_p11_manifest_5w.json`: Pre-sealed prompts, hashes, and ground truth for 5 worlds (`W01–W04` executed, `W05` unexecuted);
- `g4a_p11_results.jsonl`: Raw predictions, elapsed times, statuses, and `rule_note` explanations for all `64` `G4-A` cells;
- `n1_named_results.jsonl`: Raw records for the `16` `N1` (`F1-v2 P=7 W01`) baseline cells;
- `g4a_analysis.json`: Summary tables, Wilson CIs, `log10(E)`, and paired sign-flip test outputs;
- `frontier_stats.py`, `named_eval_helper.py`: Exact statistical and scoring scripts.

## Evidence

### 1. `N1` Baseline: `F1-v2 P=7 W01` (`16` cells)

| Model | `T0_free` | `T1_cue` | `T3_direct_teach` | `C_flawed_hint` |
|---|---:|---:|---:|---:|
| `Gemini Neon (High)` | `8/8 (264s)` | `8/8 (145s)` | `8/8 (182s)` | `8/8 (430s)` |
| `Gemini Neon (Low)` | `8/8 (199s)` | `8/8 (85s)` | `8/8 (90s)` | `8/8 (120s)` |
| `Gemini Carbon (High)` | `8/8 (721s)` | `8/8 (326s)` | `8/8 (346s)` | Timeout (`0/8, 790s`) |
| `Gemini Hydrogen (High)` | `8/8 (360s)` | `8/8 (135s)` | `8/8 (93s)` | `8/8 (172s)` |

### 2. `G4-A` (`p = 11`, `W01–W04`, `64` cells) Main Summary

| Model | Condition | Completed | Fixed-Budget Acc (`95% CI`) | Completed-Only Acc | `recomb` / `novel` | Mean Time (OK) | `log10(E)` (`p0=1/11`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `Gemini Hydrogen (High)` | `T0_free` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |
| `Gemini Hydrogen (High)` | `T1_cue` | **`4/4`** | **`32/32 (1.000)`** `[0.893,1.000]` | `1.000` | `1.000 / 1.000` | `304.8s` | **`+24.28`** |
| `Gemini Hydrogen (High)` | `T3_direct_teach` | **`4/4`** | **`32/32 (1.000)`** `[0.893,1.000]` | `1.000` | `1.000 / 1.000` | `207.5s` | **`+24.28`** |
| `Gemini Hydrogen (High)` | `C_flawed_hint` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |
| `Gemini Neon (High)` | `T0_free` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |
| `Gemini Neon (High)` | `T1_cue` | `3/4` | **`24/32 (0.750)`** `[0.579,0.868]` | **`1.000`** | `0.750 / 0.750` | `377.7s` | **`+15.80`** |
| `Gemini Neon (High)` | `T3_direct_teach` | **`4/4`** | **`32/32 (1.000)`** `[0.893,1.000]` | `1.000` | `1.000 / 1.000` | `195.0s` | **`+24.28`** |
| `Gemini Neon (High)` | `C_flawed_hint` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |
| `Gemini Neon (Low)` | `T0_free` | `4/4` | `1/32 (0.031)` `[0.006,0.157]` | `0.031` | `0.062 / 0.000` | `164.5s` | `-8.57` |
| `Gemini Neon (Low)` | `T1_cue` | `4/4` | `4/32 (0.125)` `[0.050,0.281]` | `0.125` | `0.250 / 0.000` | `117.0s` | `-5.39` |
| `Gemini Neon (Low)` | `T3_direct_teach` | `4/4` | `20/32 (0.625)` `[0.452,0.771]` | `0.625` | `0.750 / 0.500` | `93.0s` | `+11.56` |
| `Gemini Neon (Low)` | `C_flawed_hint` | `4/4` | `4/32 (0.125)` `[0.050,0.281]` | `0.125` | `0.125 / 0.125` | `159.5s` | `-5.39` |
| `Gemini Carbon (High)` | `T0_free` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |
| `Gemini Carbon (High)` | `T1_cue` | `1/4` | `8/32 (0.250)` `[0.132,0.421]` | `1.000` | `0.250 / 0.250` | `428.0s` | `-1.15` |
| `Gemini Carbon (High)` | `T3_direct_teach` | `1/4` | `8/32 (0.250)` `[0.132,0.421]` | `1.000` | `0.250 / 0.250` | `445.0s` | `-1.15` |
| `Gemini Carbon (High)` | `C_flawed_hint` | `0/4` | `0/32 (0.000)` `[0.000,0.107]` | N/A | `0.000 / 0.000` | — | `-9.63` |

### 3. Per-World Breakdown (`correct/8`, `OK`/`TO` and elapsed time)

| World | Model | `T0_free` | `T1_cue` | `T3_direct_teach` | `C_flawed_hint` |
|---|---|---|---|---|---|
| `W01` | `Neon (High)` | `0/8 (TO)` | `8/8 (370s)` | `8/8 (198s)` | `0/8 (TO)` |
| `W01` | `Neon (Low)` | `0/8 (160s)` | `0/8 (75s)` | `8/8 (100s)` | `1/8 (143s)` |
| `W01` | `Carbon (High)` | `0/8 (TO)` | `0/8 (TO)` | `0/8 (TO)` | `0/8 (TO)` |
| `W01` | `Hydrogen (High)` | `0/8 (TO)` | `8/8 (342s)` | `8/8 (389s)` | `0/8 (TO)` |
| `W02` | `Neon (High)` | `0/8 (TO)` | `8/8 (209s)` | `8/8 (182s)` | `0/8 (TO)` |
| `W02` | `Neon (Low)` | `1/8 (133s)` | `2/8 (164s)` | **`2/8 (69s)`** | `2/8 (85s)` |
| `W02` | `Carbon (High)` | `0/8 (TO)` | `8/8 (428s)` | `0/8 (TO)` | `0/8 (TO)` |
| `W02` | `Hydrogen (High)` | `0/8 (TO)` | `8/8 (188s)` | `8/8 (131s)` | `0/8 (TO)` |
| `W03` | `Neon (High)` | `0/8 (TO)` | `8/8 (554s)` | `8/8 (212s)` | `0/8 (TO)` |
| `W03` | `Neon (Low)` | `0/8 (162s)` | `1/8 (125s)` | `8/8 (106s)` | `1/8 (240s)` |
| `W03` | `Carbon (High)` | `0/8 (TO)` | `0/8 (TO)` | `8/8 (445s)` | `0/8 (TO)` |
| `W03` | `Hydrogen (High)` | `0/8 (TO)` | `8/8 (426s)` | `8/8 (144s)` | `0/8 (TO)` |
| `W04` | `Neon (High)` | `0/8 (TO)` | `0/8 (TO)` | `8/8 (188s)` | `0/8 (TO)` |
| `W04` | `Neon (Low)` | `0/8 (203s)` | `1/8 (104s)` | **`2/8 (97s)`** | `0/8 (170s)` |
| `W04` | `Carbon (High)` | `0/8 (TO)` | `0/8 (TO)` | `0/8 (TO)` | `0/8 (TO)` |
| `W04` | `Hydrogen (High)` | `0/8 (TO)` | `8/8 (263s)` | `8/8 (166s)` | `0/8 (TO)` |

### 4. Exact Two-Sided Paired Sign-Flip Tests

- **World-blocked (`N = 4` worlds, averaged across 4 models; `p_min = 0.125`)**:
  - `T3_direct_teach − T0_free`: `mean = +0.7109`, per-world `[+0.7500, +0.5312, +1.0000, +0.5625]`, `p = 0.12500`
  - `T1_cue − T0_free`: `mean = +0.5234`, per-world `[+0.5000, +0.7812, +0.5312, +0.2812]`, `p = 0.12500`
  - `T3_direct_teach − C_flawed_hint`: `mean = +0.6875`, per-world `[+0.7188, +0.5000, +0.9688, +0.5625]`, `p = 0.12500`
  - `T3_direct_teach − T1_cue`: `mean = +0.1875`, `p = 0.37500`
- **Descriptive pooled (`N = 16` model×world pairs, clustered by shared worlds)**:
  - `T3 − T0`: `+0.7109`, `p = 0.000244` (`13/16` wins, `3` ties)
  - `T1 − T0`: `+0.5234`, `p = 0.000977` (`11/16` wins, `5` ties)
  - `T3 − C_flawed_hint`: `+0.6875`, `p = 0.000488` (`12/16` wins, `4` ties)
  - `T3 − T1`: `+0.1875`, `p = 0.25000` (`5/16` wins, `10` ties)
- **Same-weights thinking-effort contrast: `Gemini Neon (High) − Gemini Neon (Low)` (`N = 4` worlds)**:
  - `T1_cue`: `mean = +0.6250`, per-world `[+1.000, +0.750, +0.875, -0.125]`, `p = 0.25000` (`W04` high-effort timed out)
  - `T3_direct_teach`: `mean = +0.3750`, per-world `[0.000, +0.750, 0.000, +0.750]`, `p = 0.50000` (**`+75.0 pp` higher at high thinking effort on both `W02` and `W04`**)
  - `T0_free`: `-0.0312` (`p = 1.00000`); `C_flawed_hint`: `-0.1250` (`p = 0.25000`)

### 5. Three-Layer Separation: Direct Observation / Source Judgment / Capability-Boundary Inference

- **Direct observation**: Escalating from mod `7` to mod `11`, every completed high-thinking cell under `T1_cue` or `T3_direct_teach` achieved **`100%`** (`Hydrogen (High)` `64/64`, `Neon (High)` `56/56` completed, `Carbon (High)` `16/16` completed), whereas `T0_free` and `C_flawed_hint` completed **`0/24`** high-thinking cells within `660s`. In sharp contrast, **`Gemini Neon (Low)` completed all `16/16` cells quickly (`69s–240s`)**: it accurately spotted the determinism violations in every `C_flawed_hint` world and stated sound abstract hypotheses, yet produced near-chance guesses under `T0_free` (`1/32`), `T1_cue` (`4/32`), and `C_flawed_hint` (`4/32`), and even dropped to `2/8` on `W02` and `W04` under `T3_direct_teach` (**vs `8/8` for same-weights `Neon (High)`, `+75.0 pp`**).
- **Source judgment**: All syllable vocabularies and bijections were generated fresh at runtime, ruling out verbatim memorization. The same-weights contrast (`Neon (High)` vs `Neon (Low)`) shows that mod-`11` failure at low effort is not a lack of conceptual vocabulary, but **premature commitment to incomplete mappings** (as illustrated by `Neon (Low)` correctly diagnosing `z_prop` contradictions on all four worlds without finishing the replacement solution). Internal weights, training corpora, and dynamic thinking budgets of closed frontier models remain undisclosed.
- **Capability-boundary inference**: These observations separate **two distinct mechanisms behind the teaching gap**: (1) for high-thinking models (`Hydrogen (High)` / `Neon (High)`), the large `T3`/`T1` vs `T0`/`C_flawed` gap manifests as a **completion-rate cliff under a fixed `660s` budget** (100% accuracy conditional on finishing); (2) for same-weights `Neon (Low)`, no run times out, yet `T1_cue` (`12.5%`) and part of `T3_direct_teach` (`W02/W04 = 25%`) collapse to near-random errors due to **incomplete derivation**. This does not rule out `T0_free` solving mod-`11` worlds under longer wall-clock budgets (e.g., `30` minutes) or with an external code interpreter.

## Uncertainties

1. **Low world count (`N = 4`) limits conservative power**: World-blocked exact two-sided sign-flip tests have `p_min = 0.125` (even though `T3 − T0`, `T1 − T0`, and `T3 − C_flawed_hint` are strictly positive in all `4/4` worlds). World `W05` in `g4a_p11_manifest_5w.json` remains sealed but unexecuted; expanding to `W05–W12` is needed for higher world-level power.
2. **Zero completions for high-thinking `T0_free` and `C_flawed_hint`**: Under the `660s` cap, no high-thinking model finished either condition, so conditional accuracy cannot be estimated. Moreover, `Carbon (High)` finished only `2/16` cells (`W02 T1` and `W03 T3`), which may reflect longer per-turn deliberation rather than weaker symbolic capability.
3. **Single model family**: No external non-Gemini API harness was stably available in this environment, so all four configurations belong to the Gemini family.
4. **No standalone `T2_atomic` (`p = 11`) check**: Unlike [frontier-teaching-gap-blind](frontier-teaching-gap-blind.md), `G4-A` did not run isolated `T2_atomic_A/B` cells; sub-task executability is inferred indirectly from `100%` completion accuracy under high-thinking `T3_direct_teach`.

## Open problems

1. **Execute `G4-A W05` and scale to `N >= 12` worlds**: Raise world-blocked exact test power to reach `p < 0.01`.
2. **Longer wall-clock budgets and standalone `T2_atomic (p=11)` controls**: Measure `T0_free` survival curves at `1,800s` and separately verify primitive mastery on `p = 11` (especially for `Neon (Low)`).
3. **Cross-family and code-interpreter ablations**: Replicate `G4-A` on Claude, OpenAI, DeepSeek, and open-weight models, and test whether providing sandboxed Python closes the `Neon (High)` vs `Neon (Low)` gap.
