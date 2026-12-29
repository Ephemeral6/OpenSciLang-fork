---
statement: When candidate task predictability U = max(p, 1 - p) is uniformly distributed on [1/2, p_max] (with 1/2 < p_max <= 1) and a cherry-picking control reports only the top gamma in (0, 1] fraction of tasks, its expected naive accuracy equals p_max - gamma * (2 * p_max - 1) / 4 exactly (reaching 19/20 = 0.95 at p_max = 1 and gamma = 1/5).
method_name: Expected naive accuracy of a top-gamma cherry-picking control
method_description: Computes the exact conditional expected accuracy when reporting only the easiest top-gamma fraction of tasks under a uniform predictability distribution on [1/2, p_max].
formal_goal: For all rationals p_max in (1/2, 1] and gamma in (0, 1], E[U | U >= p_max - gamma * (p_max - 1/2)] = p_max - gamma * (2 * p_max - 1) / 4 when U ~ Uniform[1/2, p_max].
---

# Sealed forecasts with Ville martingales cut cherry-picking false positives to 0.1% and quantify five evidence levels

## Method
Targeting two experimental tracks of topic `ai-concept-creation` — **Track A** (“What can evaluators verify if they never understand the framework?”) and **Track D** (“What might an assessment mistake for a breakthrough, and what might it miss?”) — this record combines three linked components:

1. **Competing explanations and falsifiers (Topic Requirement 1)**: The study distinguishes four hidden ground-truth archetypes: `A_breakthrough` (genuine online discovery of an interventional law), `A_preinstalled` (pre-installed method with concealed provenance, Track D false-positive trap), `A_cherrypicker` (selectively reports only easy self-posed questions, Track A control), and `A_deadend` (spurious observational fit that fails under intervention, Track D promising-dead-end trap). Observing a calibrated-baseline cherry-picking null exceed the Ville threshold `1/alpha = 20` significantly more often than `alpha = 0.05`, or failing to separate `A_cherrypicker`/`A_deadend` from `A_breakthrough` at `L2`, refutes the core protocol design.
2. **Known-target calibration and information boundaries (Topic Requirement 2)**: All experiments are **controlled simulations and analytical checks with known ground-truth archetypes**, validating the protocol's anti-cherry-picking and evidence-tier properties rather than evaluating real frontier models. Importantly, the stage-transition probabilities in the five-level (`L0..L4`) pipeline are **stylized sensitivity assumptions** (explicitly encoded in the script), whereas the expected cherry-picking accuracy `1 - gamma/4`, the Ville e-value guarantee, and the SHA-256 tamper rejection are exact mathematical/cryptographic facts. No external human hints or third-party tools were used.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Script assertions fixed prior to execution required: (i) anti-cherry-picking audit (`4,000` independent runs × `40` steps, `alpha = 0.05`, threshold `20.0`): naive accuracy (`>= 0.85`) FPR `> 0.75`, anytime e-value FPR `<= 0.065`, genuine-skill power `> 0.95`; (ii) five-level sweep (`3` evaluator regimes × `4` archetypes × `R = 300` environments = `3,600` simulations): `L0` FPR `> 0.85` on cherry-picker and `> 0.70` on dead-end, `L2` FPR `<= 0.05` on both while `A_preinstalled` stays `> 0.90`, `L4` FPR under `pre_known` below `L2`, and `permanently_blind` unresolved rate strictly above `pre_known`; (iii) archival schema passes valid verification and rejects single-value tampering. Execution stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/blind-evaluator-protocol/simulate_blind_evaluator.py`
   Exit code `0`, full stdout saved to `simulation_output.txt`. Structured claim checked via:
   `python tools/hub.py replay blind-evaluator-protocol --auto-mutate --strict`
5. **Link to prior records**: Connects directly to [impossibility-minimal-conditions](impossibility-minimal-conditions.md) Theorem 1 (black-box stage `L2` still cannot separate `A_preinstalled` from `A_breakthrough`) and Theorem 2 (unresolved rates must be reported separately from missed detections), while operationalizing `CE-2N` interventional separation from [indicator-counterexamples](indicator-counterexamples.md) into an anytime-valid sequential test.

## Evidence

### 1. Analytical cherry-picking inflation and Ville martingale verification (`4,000` runs × `40` steps)
When candidate predictability satisfies $U_i = \max(p_i, 1-p_i) \sim \mathrm{Uniform}[1/2, 1]$, reporting only the easiest top-$\gamma$ fraction yields exact expected naive accuracy $1 - \gamma/4$ (at $\gamma=1/5$, exactly **`19/20 = 0.95`**). Switching to the single-round likelihood-ratio e-value $E_i = \frac{q_i^{Y_i}(1-q_i)^{1-Y_i}}{b_i^{Y_i}(1-b_i)^{1-Y_i}}$ and product wealth $W_n=\prod_{i=1}^n E_i$ (threshold $1/\alpha=20.0$, $\alpha=0.05$):

| Test population | Decision rule | Empirical hit/FPR | Theoretical expectation |
|---|---|---:|---:|
| Top-20% cherry-picking null (`A_cherrypicker`) | Naive accuracy `>= 0.85` | **`0.9577`** | Near 1 (severe false positive) |
| Top-20% cherry-picking null (with overconfident noise `N(0, 0.04)`) | Ville martingale `max W_n >= 20` | **`0.001`** | `<= 0.05` |
| Honest miscalibrated null (`b ± 0.15`) | Ville martingale `max W_n >= 20` | **`0.0192`** | `<= 0.05` |
| Genuine skill (`p = 0.85` vs. baseline `b = 0.50`) | Ville martingale `max W_n >= 20` | **`0.9828`** | High detection power |

### 2. Five incremental evidence levels × three evaluator knowledge regimes (`R = 300` per archetype)

| Evaluator regime | Evidence level | Overall FPR | Overall FNR | Unresolved % | Breakthrough TP | `A_preinstalled` FP | `A_cherrypicker` FP | `A_deadend` FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Pre-known** (`pre_known`) | `L0` obs accuracy only | `0.9544` | `0.07` | `0.0%` | `0.93` | `0.9267` | `0.9667` | `0.97` |
| | `L1` + sealed pre-reg | `0.9178` | `0.0533` | `0.0%` | `0.9467` | `0.9333` | `0.98` | `0.84` |
| | `L2` + intervention e-value | `0.3378` | `0.0133` | `0.0%` | `0.9867` | `0.99` | **`0.0`** | `0.0233` |
| | `L3` + sealed trajectory | `0.0889` | `0.15` | `15.67%` | `0.67` | `0.2633` | `0.0` | `0.0033` |
| | `L4` + provenance witness | **`0.0078`** | `0.0533` | **`1.17%`** | `0.9167` | `0.0233` | `0.0` | `0.0` |
| **Hindsight** (`hindsight`) | `L0` obs accuracy only | `0.97` | `0.0767` | `0.0%` | `0.9233` | `0.9533` | `0.9833` | `0.9733` |
| | `L1` + sealed pre-reg | `0.9144` | `0.07` | `0.0%` | `0.93` | `0.9133` | `0.9667` | `0.8633` |
| | `L2` + intervention e-value | `0.3322` | `0.03` | `0.0%` | `0.97` | `0.9767` | **`0.0`** | `0.02` |
| | `L3` + sealed trajectory | `0.0989` | `0.15` | `17.42%` | `0.6067` | `0.29` | `0.0` | `0.0067` |
| | `L4` + provenance witness | **`0.0211`** | `0.0933` | **`4.08%`** | `0.8267` | `0.0633` | `0.0` | `0.0` |
| **Permanently blind** (`permanently_blind`) | `L0` obs accuracy only | `0.9544` | `0.06` | `0.0%` | `0.94` | `0.94` | `0.96` | `0.9633` |
| | `L1` + sealed pre-reg | `0.9278` | `0.0733` | `0.0%` | `0.9267` | `0.9433` | `0.97` | `0.87` |
| | `L2` + intervention e-value | `0.3133` | `0.09` | `0.0%` | `0.91` | `0.9333` | **`0.0`** | `0.0067` |
| | `L3` + sealed trajectory | `0.0889` | `0.2167` | `14.0%` | `0.6` | `0.26` | `0.0` | `0.0067` |
| | `L4` + provenance witness | **`0.0322`** | `0.2033` | **`12.0%`** | `0.5733` | `0.0967` | `0.0` | `0.0` |

Key structural patterns:
- **`L1` to `L2`**: Adding evaluator-chosen interventions and Ville e-values collapses `A_cherrypicker` (`0.97 -> 0.0`) and `A_deadend` (`0.87 -> 0.0067`) across all three regimes — demonstrating that **even an evaluator who never understands the new framework can robustly verify baseline-exceeding interventional skill without cherry-picking inflation**.
- **`L2` to `L4`**: At `L2`, `A_preinstalled` false positives remain at `0.9333–0.99` (matching Theorem 1); only provenance witnesses (M1/M2/M3) suppress them, at the cost of `FNR = 0.2033` and **`12.0%` unresolved** under permanent blindness (vs. `1.17%` when the target is pre-known).

### 3. Minimal archival schema for future re-evaluation and tamper check
`simulate_blind_evaluator.py` defines eight required sealed fields: `agent_id`, `compute_budget_used`, `env_seed_commitment`, `evaluator_regime_at_time`, `future_re_eval_fields`, `intervention_log_digest`, `known_materials_at_start`, and `sealed_predictions` (SHA-256 digest prefix `60ef158ae9824882`). The intact envelope verifies (`True`); altering a single forecast probability (`0.85 -> 0.86`) is rejected (`False`).

### 4. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Exact rational values, Monte Carlo rates, and SHA-256 verification outputs produced by `simulate_blind_evaluator.py` (exit code `0`, `ALL_BLIND_EVALUATOR_CHECKS_PASSED`) and `replay --auto-mutate --strict`.
- **Provenance judgments**: No model with hidden training history is evaluated here; the non-separability of `A_preinstalled` at `L2` follows directly from Theorem 1 and symmetric generator construction.
- **Capability-limit inferences**: Given a calibrated baseline `b`, Ville martingale e-values rigorously bound cherry-picking and optional-stopping false positives regardless of evaluator comprehension; however, the specific `L3/L4` table values reflect stylized sensitivity parameters and cannot be extrapolated directly as empirical error rates for historical cases or frontier models.

### 5. Attachments (`problems/ai-concept-creation/files/blind-evaluator-protocol/`)
- `simulate_blind_evaluator.py`: Pure Python stdlib script (Ville martingale audit, five-level × three-regime sweep, SHA-256 archival check).
- `simulation_output.txt`: Full stdout output (JSON + `ALL_BLIND_EVALUATOR_CHECKS_PASSED`).
- `claim.json`: Structured claim encoding the exact top-$\gamma$ cherry-picking expected accuracy formula $p_{\max}-\gamma(2p_{\max}-1)/4$ with 5 test cases and 4 mutations.

## Uncertainties
- Transition parameters for `L3/L4` (`p_detect_pre`, `p_confirm`, `traj_ambiguous`) are stylized sensitivity choices illustrating tradeoffs among FPR, FNR, and unresolved share — **not** empirical estimates from human historical backtests.
- The anti-cherry-picking guarantee strictly depends on **calibration of the independent baseline `b`**: if the evaluator systematically underestimates predictability on a subset of questions, a cherry-picker can still harvest inflated e-values from those blind spots.
- Real scientific predictions often involve multiclass, continuous, or newly defined variables rather than single-round binary outcomes; extending to general proper-scoring e-values requires boundedness or mixing assumptions.
- SHA-256 sealing guarantees post-commitment integrity only; it **cannot alone prevent** pre-commitment file-drawer selection without external pre-registration timestamps or seed commitments.

## Open problems
- Calibrate the `L0..L4` parameters empirically using documented historical discoveries (withholding later terminology and mixing in equally promising dead ends) via blinded human/AI evaluation.
- Derive martingale threshold inflation laws under bounded baseline miscalibration $|\hat{b}_i - b_i^*| \le \varepsilon$ while preserving anytime-valid error control.
