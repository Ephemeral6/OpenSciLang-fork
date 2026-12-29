---
statement: When a pre-installed agent's latent-evidence gate approximates the online Bayesian kernel within per-step total variation error <= eps in [0, 1], after T >= 1 rounds of arbitrary adaptive black-box interaction the full-transcript total variation distance satisfies D_TV <= min(1, T * eps).
method_name: Additive chain-rule TV upper bound for approximate gating
method_description: Accumulates the worst-case per-step total variation approximation error eps across T adaptive rounds and clips the distance at 1.
formal_goal: For all integers t_steps >= 1 and rationals eps in [0, 1], if sup_{a,h} D_TV(K_pre(.|a,h), K_ind(.|a,h)) <= eps, then for every adaptive evaluator strategy E, D_TV(P_pre^E, P_ind^E) <= min(1, t_steps * eps).
---

# Approximate-gating distinguishability scales as T*eps and 1-(1-eps)^T with KL bounds

## Method
Directly answering Open Problem #1 of [impossibility-minimal-conditions](impossibility-minimal-conditions.md) (“Under approximate gating tolerance $\varepsilon > 0$, how does the maximum adaptive distinguishing distance $D_{\mathrm{TV}}$ scale with $\varepsilon$ and horizon $T$?”), this record establishes upper bounds, a tight saturating construction, exact rational Bellman dynamic-programming checks, and KL/horizon scaling tables.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests whether Theorem 1's exact indistinguishability collapses immediately under tiny approximation error $\varepsilon > 0$ — (a) exponential adaptive amplification enabling separation in very few rounds vs. (b) chain-rule stability forcing at least $\Omega(1/\varepsilon)$ rounds (or $\Omega(1/\eta)$ under KL error). Any adaptive tree whose exact DP distance strictly exceeds $\min(1, T\varepsilon)$, or any $T\eta \ge 2$ case where Bretagnolle–Huber fails to beat Pinsker, refutes the result.
2. **Known targets and information boundaries (Topic Requirement 2)**: All constructions are **formal boundary checks with explicitly known perturbation parameters $\varepsilon$ and $\eta$**, not evaluations of frontier models with undisclosed training histories. All priors, likelihoods, and perturbations are defined openly in `verify_approximate_gating.py` with no external hints or third-party tools.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Assertions fixed prior to running required: (i) across $\varepsilon \in \{0, 1/100, 1/20, 1/10, 1/5, 1/2\}$ and $T \in \{1, 2, 3\}$, exact `Fraction` DP satisfies $D_{\mathrm{TV}}^{\mathrm{DP}} \le \min(1, T\varepsilon)$ in every cell; (ii) exact equality $D_{\mathrm{TV}}^{\mathrm{DP}} = \varepsilon$ at $T=1, \varepsilon \le 1/5$; (iii) strict sub-additivity $1-(1-\varepsilon)^T < T\varepsilon$ for $T \ge 2, 0 < \varepsilon \le 1/5$; (iv) Bretagnolle–Huber strictly tighter than Pinsker whenever $T\eta \ge 2.0$; (v) spot checks `eps=1/10, T=2 -> 19/100` and `T=3 -> 271/1000`. Stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/approximate-gating-scaling/verify_approximate_gating.py`
   Exit code `0`, stdout saved as `verification_output.txt`. Structured claim checked via:
   `python tools/hub.py replay approximate-gating-scaling --auto-mutate --strict`
5. **Summary of scaling laws**:
   - **Additive TV chain rule**: $\max_E D_{\mathrm{TV}}(P_{\mathrm{pre}}^E, P_{\mathrm{ind}}^E) \le \min(1, T\varepsilon)$; reaching separation $\tau$ requires at least $T_{\min}^{\mathrm{add}}=\lceil \tau/\varepsilon \rceil$ rounds.
   - **Tight independent-coupling rate**: On a binary product channel $\mathrm{Bernoulli}(1)^T$ vs. $\mathrm{Bernoulli}(1-\varepsilon)^T$ (per-step TV exactly $\varepsilon$), $D_{\mathrm{TV}}=1-(1-\varepsilon)^T$ exactly (strictly tighter than $T\varepsilon$ for $T \ge 2, 0<\varepsilon<1$), needing $T_{\min}^{\mathrm{ind}}=\lceil \ln(1-\tau)/\ln(1-\varepsilon)\rceil$ rounds.
   - **KL chain-rule bounds**: Under per-step KL $\le \eta$, Pinsker gives $\min(1, \sqrt{T\eta/2})$ while Bretagnolle–Huber gives $\sqrt{1-e^{-T\eta}}$; Pinsker is tighter at small $T\eta$ and Bretagnolle–Huber is strictly tighter for large $T\eta$ ($\ge 2$) and stays below `1`.

## Evidence

### 1. Exact rational DP verification (2 actions × 4 outcomes, all deterministic adaptive trees)

| Per-step error $\varepsilon$ | $T=1$ DP exact | $T=2$ DP exact (float) | $T=2$ tight $1-(1-\varepsilon)^2$ | $T=2$ additive $2\varepsilon$ | $T=3$ DP exact (float) | $T=3$ tight $1-(1-\varepsilon)^3$ | $T=3$ additive $3\varepsilon$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `0` | `0` | `0` | `0` | `0` |
| `1/100` | `1/100` | `47/3125` (`0.01504`) | `199/10000` (`0.0199`) | `1/50` (`0.02`) | `15234796/883203125` (`0.017249`) | `29701/1000000` (`0.029701`) | `3/100` (`0.03`) |
| `1/20` | `1/20` | `193/2500` (`0.0772`) | `39/400` (`0.0975`) | `1/10` (`0.1`) | `7227759/80750000` (`0.089508`) | `1141/8000` (`0.142625`) | `3/20` (`0.15`) |
| `1/10` | `1/10` | `797/5000` (`0.1594`) | `19/100` (`0.19`) | `1/5` (`0.2`) | `3154541/16625000` (`0.189747`) | `271/1000` (`0.271`) | `3/10` (`0.3`) |
| `1/5` | `1/5` | `847/2500` (`0.3388`) | `9/25` (`0.36`) | `2/5` (`0.4`) | `37589/87500` (`0.429589`) | `61/125` (`0.488`) | `3/5` (`0.6`) |
| `1/2` | `1/2` | `209/325` (`0.643077`) | `3/4` (`0.75`) | `1` | `11487867/15925000` (`0.721373`) | `7/8` (`0.875`) | `1` |

At $\varepsilon=0$ this recovers Theorem 1 of [impossibility-minimal-conditions](impossibility-minimal-conditions.md) (`0` identically), while small approximate error yields smooth linear/sub-additive growth rather than instant collapse.

### 2. KL bound comparison (Pinsker vs. Bretagnolle–Huber, selected rows)

| $\eta$ (nats) | $T$ | $T\eta$ | Pinsker bound | Bretagnolle–Huber bound | Tighter bound |
|---:|---:|---:|---:|---:|---:|
| `0.01` | `5` | `0.05` | **`0.158114`** | `0.220841` | `0.158114` |
| `0.01` | `10` | `0.1` | **`0.223607`** | `0.308484` | `0.223607` |
| `0.01` | `50` | `0.5` | **`0.5`** | `0.627271` | `0.5` |
| `0.05` | `5` | `0.25` | **`0.353553`** | `0.470318` | `0.353553` |
| `0.05` | `10` | `0.5` | **`0.5`** | `0.627271` | `0.5` |
| `0.05` | `50` | `2.5` | `1.0` | **`0.958079`** | `0.958079` |
| `0.25` | `5` | `1.25` | **`0.790569`** | `0.844686` | `0.790569` |
| `0.25` | `10` | `2.5` | `1.0` | **`0.958079`** | `0.958079` |
| `0.25` | `50` | `12.5` | `1.0` | **`0.999998`** | `0.999998` |

### 3. Minimum interaction rounds to reach separation $\tau$ (selected rows)

| Target TV $\tau$ | Per-step error $\varepsilon$ | Additive lower bound $T_{\min}^{\mathrm{add}}$ | Saturating ind. $T_{\min}^{\mathrm{ind}}$ |
|---:|---:|---:|---:|
| `0.1` | `0.01` | `10` | `11` |
| `0.1` | `0.05` | `2` | `3` |
| `0.1` | `0.1` | `1` | `1` |
| `0.5` | `0.01` | `50` | `69` |
| `0.5` | `0.05` | `10` | `14` |
| `0.5` | `0.1` | `5` | `7` |
| `0.9` | `0.01` | `90` | `230` |
| `0.9` | `0.05` | `18` | `45` |
| `0.9` | `0.1` | `9` | `22` |

### 4. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Exact rational DP results, KL bound tables, and horizon lower bounds output by `verify_approximate_gating.py` (exit code `0`, `APPROXIMATE_GATING_SCALING_VERIFIED`).
- **Provenance judgments**: Perturbation parameters $\varepsilon, \eta$ are explicitly known; no hidden pretraining history is involved.
- **Capability-limit inferences**: Theorem 1's black-box obstacle is **robust** rather than a measure-zero edge case: when approximation error $\varepsilon$ is small, evaluators still require $\Omega(1/\varepsilon)$ adaptive rounds to achieve strong statistical separation, explaining why short-horizon behavioral tests miss well-gated pre-installed knowledge.

### 5. Attachments (`problems/ai-concept-creation/files/approximate-gating-scaling/`)
- `verify_approximate_gating.py`: Pure Python stdlib exact DP and KL/horizon verification script.
- `verification_output.txt`: Full stdout output (JSON + `APPROXIMATE_GATING_SCALING_VERIFIED`).
- `claim.json`: Structured claim encoding the additive chain-rule bound `min(1, t_steps * eps)` with 5 test cases and 4 mutations.

## Uncertainties
- Exact DP covers one 2-action × 4-outcome parameterized perturbation up to $T = 3$ (the general upper bound $\min(1, T\varepsilon)$ holds for all $T$ by chain rule).
- Real finite-capacity neural networks typically exhibit non-uniform error (much larger on rare counterfactual inputs than on average), whereas these bounds assume a uniform worst-case bound $\sup_{a,h} D_{\mathrm{TV}} \le \varepsilon$.
- `replay` checks only rational test cases and mutations, not the general measure-theoretic chain-rule proof.

## Open problems
- Characterize the sample complexity of finding “seam actions” under **non-uniform gating error** where $\varepsilon_{\mathrm{rare}} \gg \varepsilon_{\mathrm{avg}}$.
- Measure empirical per-step error $\varepsilon$ and effective distinguishing horizon $T$ in distilled neural models approximating an online Bayesian rule synthesizer.
