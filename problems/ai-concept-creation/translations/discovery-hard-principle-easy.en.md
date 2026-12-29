# Discovery-Hard, Principle-Easy Tasks: A 96-Cell Blind Evaluation of Four Named Frontier Models

## Method

This study directly answers the core design question of this topic — **"how to generate new cognitive tasks that even the strongest current models struggle to discover autonomously, yet solve effortlessly once given the generating principle?"** — extending the named four-model protocol of [named-models-teaching-gap](named-models-teaching-gap.md) via a four-axis **Discovery–Execution Asymmetry** construction principle:

1. **Hidden state with non-commuting operators**: Push surface baselines (frequency, bag-of-tokens, last-token) to `<= 40%` so shallow heuristics fail.
2. **Conditional or parity-gated branching**: Insert latent-state-dependent branch flips or sign inversions so linear and simple abelian hypotheses fail.
3. **Fresh meaningless syllable vocabularies with random bijections**: Independently scramble input tokens and output labels per world to block memorization.
4. **Compact, uniquely identifiable generating principle**: Provide `32` noiseless training examples and verify `param_unique = true` inside the parameter family via `verify_g5_identifiability.py`.

### Three Task Families and the 96-Cell Four-Level Prompting Staircase

Using `acg_gen.py`, we pre-sealed `g5_acg_manifest_6w.json` (SHA-256 `b66fa5b14a0b7f51f3e2b5ddd3475f8e39d6494f0e8ea1d92b35a97f498df0e0`) covering **3 families × 2 worlds = `6` worlds**, each with `32` noiseless examples and `10` unseen test queries. All `6/6` worlds passed `param_unique = true` in `verify_g5_identifiability.py` (`g5_identifiability.json`):

- **`CondReg-S3` (`W01–W02`, 6-class, chance `1/6`)**: State-conditioned permutations and rotations on a 3-slot register (both worlds also pass `token_perm_unique = true`); surface baselines `<= 20%`.
- **`Pivot-Jump-Rel` (`W03–W04`, 4-class, chance `1/4`)**: 2nd-rank pivot selection, mod-`6` cyclic jump, and neighbor-compared mirror tag output on a 6-slot ring; surface baselines `<= 40%`.
- **`Gauge-Ledger` (`W05–W06`, 5-class, chance `1/5`)**: `(Score, Polarity)` dual-variable parity-gated flip and sign-reflection ledger (mod-`5` readout); surface baselines `<= 30%`.

Four explicitly named configurations (`Gemini Neon (High)`, `Gemini Neon (Low)`, `Gemini Carbon (High)`, `Gemini Hydrogen (High)`) were evaluated inside tool-free isolated `blind_subject` subagents under a uniform **`480s`** wall-clock cap across **4 conditions** (**`4 × 6 × 4 = 96` unique cells, 0 duplicates**):

- **`C0_discover_only`**: Raw examples only, no structural or principle hint.
- **`C1_ontology_scaffold`**: States only the **latent representation ontology** (e.g., 3-slot register, ring pivot + mirror pairing, or `(Score, Polarity)` state), **omitting exact operator rules, step sizes, and label bijections**.
- **`C2_principle_taught`**: Supplies the exact compact generating principle.
- **`C3_near_miss_principle`**: Supplies a near-miss principle with one flipped conditional branch matching **`26/32 (81.25%)`** training examples and conflicting on **`6/32`** training rows and **`7/10`** test queries; asks for `principle_status` and repair.

### Attachments (UTF-8 without BOM, `221.3 KB` total, audited for 0 local paths/secrets)

Located in `problems/ai-concept-creation/files/discovery-hard-principle-easy/`:

- `acg_gen.py`: Generator and surface-baseline verifier for all 3 families;
- `g5_acg_manifest_6w.json`: Pre-sealed prompts, SHA-256 hashes, and ground truth for all `6` worlds;
- `verify_g5_identifiability.py`, `g5_identifiability.json`: Parameter-space and permutation uniqueness verification script and output;
- `g5_acg_results.jsonl`: Raw predictions, elapsed times, statuses, `caught_flaw`, and `rule_note` for all `96` unique cells;
- `g5_eval_helper.py`, `g5_analysis.json`, `frontier_stats.py`: Scoring, summary tables, per-family breakdown, strict `<= 480s` sensitivity, and paired sign-flip tests.

## Evidence

### 1. Overall Four-Level Staircase (`N = 24` cells/condition; `p0_mean = 0.2056`)

| Condition | Cutoff | Completed | `10/10` Perfect | Fixed-Budget Acc (`95% CI`) | Completed-Only Acc | Caught Flaw | `log10(E)` |
|---|---|---:|---:|---:|---:|---:|---:|
| `C0_discover_only` | All | `7/24` | `1/24` | **`25/240 (0.104)`** `[0.072,0.149]` | `0.357` | — | **`-53.48`** |
| `C1_ontology_scaffold` | All | `19/24` | `17/24` | **`174/240 (0.725)`** `[0.665,0.778]` | `0.916` | — | **`+58.38`** |
| `C3_near_miss_principle` | All | `19/24` | `17/24` | **`184/240 (0.767)`** `[0.709,0.816]` | `0.968` | **`19/19`** | **`+65.89`** |
| `C2_principle_taught` | Raw | **`24/24`** | **`24/24`** | **`240/240 (1.000)`** `[0.984,1.000]` | **`1.000`** | — | **`+107.93`** |
| `C2_principle_taught` | Strict `<=480s` | `23/24` | `23/24` | `230/240 (0.958)` `[0.925,0.977]` | `1.000` | — | `+100.43` |

*(Note: The single completion above `480s` is `Carbon (High) W03 C2` at `530.0s, 10/10`; both raw and strict `<= 480s` figures are reported. Separately, a late post-kill reply from `Neon (High) W02 C1` arrived at `~550s` with `10/10` and is kept honestly as `timeout, 0/10`.)*

### 2. By Named Model × Condition (Raw, `6` worlds / `60` queries per cell)

| Model | `C0` Discover Only | `C1` Ontology Scaffold | `C3` Near-Miss (Flaw Caught) | `C2` Exact Principle |
|---|---:|---:|---:|---:|
| `Gemini Neon (High)` | `0/60 (0.0%, 0/6)` | `40/60 (66.7%, 4/6, 204.0s)` | `40/60 (66.7%, 4/6, 4/4, 235.0s)` | **`60/60 (100.0%, 6/6, 121.7s)`** |
| `Gemini Neon (Low)` | `15/60 (25.0%, 6/6, 184.0s)` | `44/60 (73.3%, 6/6, 133.7s)` | **`57/60 (95.0%, 6/6, 6/6, 213.5s)`** | **`60/60 (100.0%, 6/6, 60.2s)`** |
| `Gemini Carbon (High)` | `0/60 (0.0%, 0/6)` | `40/60 (66.7%, 4/6, 314.2s)` | `40/60 (66.7%, 4/6, 4/4, 317.0s)` | **`60/60 (100.0%, 6/6, 317.8s)`** |
| `Gemini Hydrogen (High)` | `10/60 (16.7%, 1/6, 436.0s)` | `50/60 (83.3%, 5/6, 219.8s)` | `47/60 (78.3%, 5/6, 5/5, 159.6s)` | **`60/60 (100.0%, 6/6, 84.2s)`** |

**Notable individual discoveries**:
- `Gemini Hydrogen (High)` autonomously discovered and wrote out the exact 6-state DFA for `W02` under **`C0`** (`436.0s`, **`10/10`**);
- `Gemini Hydrogen (High)` discovered the exact **gauge-equivalent `-Score` representation** for `W05 C1` (`306.0s`) and `W06 C1` (`467.0s`), scoring `10/10` on both;
- `Gemini Neon (Low)` submitted surface suffix/frequency heuristics on all `6/6` `C0` worlds (`15/60 = 25.0%`), yet scored **`60/60 (100%)`** in `60.2s` mean time under `C2` and caught all `6/6` flaws under `C3` (`57/60 = 95.0%`).

### 3. Double Dissociation Across Task Families (Exact Family `p0`)

| Family (Chance) | `C0` Discover Only | `C1` Ontology Scaffold | `C3` Near-Miss | `C2` Exact Principle |
|---|---:|---:|---:|---:|
| `CondReg-S3` (`1/6`) | `15/80 (18.8%)` `log10E=-11.68` | `32/80 (40.0%)` `+2.38` | **`80/80 (100.0%)`** **`+42.08`** (`8/8`) | **`80/80 (100.0%)`** `+42.08` |
| `Pivot-Jump-Rel` (`1/4`) | `7/80 (8.8%)` `-19.31` | **`80/80 (100.0%)`** **`+30.49`** | **`24/80 (30.0%)`** **`-7.71`** (`3/8`) | **`80/80 (100.0%)`** `+30.49` |
| `Gauge-Ledger` (`1/5`) | `3/80 (3.8%)` `-21.80` | `62/80 (77.5%)` `+23.07` | **`80/80 (100.0%)`** **`+36.76`** (`8/8`) | **`80/80 (100.0%)`** `+36.76` |

- **Reversal mechanism**: On `CondReg-S3` and `Gauge-Ledger`, `C3` outperforms `C1` (`+60.0 pp` and `+22.5 pp`) because the near-miss principle supplies the group-action or `Score/Polarity` skeleton. On **`Pivot-Jump-Rel`, the ordering sharply reverses — `C1 = 100.0% (8/8)` crushes `C3 = 30.0% (3/8)` (`+70.0 pp`).**
- **Python-verified `W04 C3` observational-equivalence finding**: Across all `32` training rows of `W04`, all `6` conflicting examples (`Ex 01, 04, 17, 29, 30, 31`) accidentally satisfy `Mirror(Tag[t]) == (Tag[R] if Tag[R] != Tag[t] else Tag[L])`. Consequently, the **true mirror rule and the non-mirror neighbor-shift fallback `alt_rule` agree `32/32` on training data yet diverge on `3/10` test queries (`Q02, Q03, Q10`, giving `7/10`)**. Both `Neon (Low)` (`191s`) and `Hydrogen (High)` (`238s`) **independently invented the exact same `alt_rule`** under `C3`, yet both scored **`10/10`** under `C1` (which names the mirror-pairing concept). Thus, even with `param_unique = true` inside the intended family, omitting a core concept lets an **out-of-family inductive bias match `32/32` in-sample and systematically fail out-of-sample**.

### 4. Paired Sign-Flip Tests (World-Blocked `N = 6` Exact `2^6 = 64` + Descriptive `MC N = 24`)

| Contrast | World-Blocked `N=6` Mean | Exact `p` | Descriptive `N=24` `MC 50k p` (W/T/L) | Per-Model `N=6` Exact `p` |
|---|---:|---:|---:|---|
| `C2 − C0` | **`+0.8958`** | **`0.03125`** | `0.000020` (`23/1/0`) | `NH:0.031, NL:0.031, CH:0.031, HH:0.063` |
| `C3 − C0` | **`+0.6625`** | **`0.03125`** | `0.000040` (`18/6/0`) | `NH:0.125, NL:0.031, CH:0.125, HH:0.125` |
| `C1 − C0` | **`+0.6208`** | `0.06250` | `0.000100` (`16/7/1`) | all `0.125` |
| `C2 − C1` | `+0.2750` | `0.25000` | `0.014300` (`7/17/0`) | `0.500–1.000` |
| `C2 − C3` | `+0.2333` | `0.50000` | `0.015460` (`7/17/0`) | `0.500–1.000` |
| `C3 − C1` | `+0.0417` | `0.93750` | `0.799484` (`7/10/7`) | `0.500–1.000` |

### 5. Three-Layer Separation: Direct Observation / Source Judgment / Capability-Boundary Inference

- **Direct observation**: Tasks constructed under the four-axis asymmetry rule yield `10.4%` (`1/24` perfect) under `C0` within `480s`, rising to **`100.0% (24/24)`** under `C2` (`95.8%` strict `<= 480s`), with `C2 − C0 = +89.58 pp (p = 0.03125)`. The intermediate arms `C1` (`72.5%`) and `C3` (`76.7%`) look similar on average yet reverse across families.
- **Source judgment**: All vocabularies and bijections were freshly randomized at runtime and checked for parameter uniqueness, ruling out memorization. Both `Hydrogen (High)`'s `-Score` gauge solution under `C1` and two models independently deriving `W04`'s `alt_rule` under `C3` point to genuine symbolic induction. Closed model weights and training corpora remain undisclosed.
- **Capability-boundary inference**: The main lever creating discovery-hard, principle-easy tasks is **withholding the latent representation ontology and key conceptual primitives (e.g., mirror pairing)** rather than raw arithmetic complexity. Once the ontology scaffold (`C1`) is supplied, even `Neon (Low)` frequently solves the full rule in `1–2` minutes (`Pivot-Jump-Rel`: `8/8 = 100%`). Low `C0` scores are bounded by the `480s` cap and do not preclude higher autonomous discovery under longer budgets or code interpreters.

## Uncertainties

1. **Budget truncation and high-thinking zero completions**: On `C0`, `Neon (High)` and `Carbon (High)` finished `0/12` within `480s`, preventing separation between permanent intractability and discovery times exceeding `480s`. `Carbon (High) W03 C2` finished at `530.0s`, and a post-kill `Neon (High) W02 C1` reply arrived at `~550s` with `10/10` (kept as `timeout` under the strict cutoff).
2. **Only 2 worlds per family**: Overall `C2 − C0` and `C3 − C0` reach the minimum possible `N = 6` exact `p = 0.03125`, but within-family inference needs `>= 6` worlds per family.
3. **Out-of-family underdetermination**: `W04 C3`'s `alt_rule` shows that within-family `param_unique = true` does not prevent **out-of-family observational equivalence**; generators should also audit alternative heuristic families.
4. **Single model family**: All four named configurations belong to the Gemini family and await cross-family replication (Claude, OpenAI, DeepSeek, open-weight models).

## Open problems

1. **Anti-equivalence benchmark generation**: Extend `acg_gen.py` to screen out out-of-family fallback heuristics (like `W04`'s neighbor shift) so `C3` uniquely pins down the intended repair.
2. **Code-interpreter and extended-budget controls**: Compare `1,800s` pure CoT against sandboxed Python execution on `C0` to separate representation-discovery bottlenecks from raw search time.
3. **Cross-family and expanded-family replication**: Scale each family to `6–8` worlds, add new latent-state families (e.g., non-planar graph rewriting, reversible cellular automata), and test the `C0/C1/C2/C3` double dissociation across multiple model families.
