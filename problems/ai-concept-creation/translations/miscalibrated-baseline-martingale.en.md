---
statement: When an evaluator's estimated baseline probability b_hat in (0, 1) underestimates the true null probability b* = b_hat + eps, the exact null expectation of the naive single-round likelihood-ratio e-value for forecast q is 1 + eps * (q - b_hat) / (b_hat * (1 - b_hat)), which strictly exceeds 1 whenever eps > 0 and q > b_hat, breaking the supermartingale property.
method_name: Exact null expectation drift of a naive e-value under baseline underestimation
method_description: Computes the exact single-round expectation of the naive binary likelihood-ratio e-value when the true probability b* = b_hat + eps deviates from the evaluator's estimate b_hat.
formal_goal: For all rationals q, b_hat in (0, 1) and eps with b_hat + eps in [0, 1], (b_hat + eps) * (q / b_hat) + (1 - b_hat - eps) * ((1 - q) / (1 - b_hat)) = 1 + eps * (q - b_hat) / (b_hat * (1 - b_hat)).
---

# Baseline underestimation drives naive martingale false positives to 81.53%; eps-deflated e-values hold FPR at 0% with quantified power cost

## Method
Directly answering Open Problem #2 of [blind-evaluator-protocol](blind-evaluator-protocol.md) (“How should martingale thresholds adapt under bounded baseline miscalibration $|\hat{b}_i - b_i^*| \le \varepsilon$?”), this record provides exact rational checks, adversarial cherry-picking simulations, and a genuine-skill power-cost curve.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests whether e-value anti-cherry-picking remains valid under mild baseline miscalibration — (a) naive e-values still control FPR vs. (b) an adversary exploits underestimation drift to accumulate inflated wealth. Observing $\mathbb{E}_{b^*}[E^{(\varepsilon)}] > 1$ on any valid grid point, robust FPR exceeding `0.055` under adversarial simulation, or naive FPR failing to surge at `eps = 0.15` refutes the claim.
2. **Known targets and information boundaries (Topic Requirement 2)**: All experiments are **formal and Monte Carlo calibrations with explicitly known $b^*$ and error bound $\varepsilon$**, not evaluations of undisclosed frontier models. Seeds (`202603`, `202604`), adversarial strategy, and skill target are fully disclosed in `verify_robust_martingale.py`, with no external hints or third-party tools.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Assertions fixed prior to running required: (i) exact rational drift identity and robust expectation `<= 1` across all `300` grid points; (ii) adversarial simulation (`4,000` runs × `100` steps, `b_hat=0.50, alpha=0.05, q_adv=b_hat+eps`): robust FPR `<= 0.055` everywhere and naive FPR `> 0.30` for `eps >= 0.10`; (iii) power curve (`2,000` runs × `50` steps, `p*=0.85, b_hat=0.50`): power reaches `0.0` by `eps >= 0.35`. Stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/miscalibrated-baseline-martingale/verify_robust_martingale.py`
   Exit code `0`, stdout saved as `verification_output.txt`. Structured claim checked via:
   `python tools/hub.py replay miscalibrated-baseline-martingale --auto-mutate --strict`
5. **Robust correction**: Deflating the denominator by error bound $\varepsilon$:
   $$E_i^{(\varepsilon)}(q_i, \hat{b}_i, y_i) = \frac{q_i^{y_i}(1-q_i)^{1-y_i}}{\min(1, \hat{b}_i+\varepsilon)^{y_i}\cdot\min(1, 1-\hat{b}_i+\varepsilon)^{1-y_i}}$$
   guarantees $\mathbb{E}_{b^*}[E^{(\varepsilon)}]\le 1$ for every $b^*\in[\hat{b}-\varepsilon,\hat{b}+\varepsilon]$ and every $q\in(0,1)$, restoring Ville's anytime-valid inequality.

## Evidence

### 1. Exact rational grid verification (`300` points)
Across $\hat{b}\in\{1/5,2/5,1/2,3/5,4/5\}$, $q\in\{1/10,3/10,1/2,7/10,9/10\}$, $\varepsilon\in\{0,1/50,1/20,1/10\}$ and endpoints/midpoints:
- Naive expectation formula $1+(b^*-\hat{b})(q-\hat{b})/(\hat{b}(1-\hat{b}))$ matches identically everywhere, peaking at **`23/16` (`1.4375`)**;
- Robust e-value null expectation never exceeds **`1` (`1.0`)** across all `300` checks;
- Spot check ($\hat{b}=1/2, \varepsilon=1/20, q=4/5, b^*=11/20$): naive expectation is **`53/50` (`1.06`)** vs. robust expectation **`53/55` (`< 1`)**.

### 2. Adversarial underestimation cherry-picking (`4,000` runs × `100` steps, $\alpha=0.05$)

| Error bound $\varepsilon$ | True prob $b^*=\hat{b}+\varepsilon$ | Naive e-value anytime FPR | $\varepsilon$-deflated robust FPR |
|---:|---:|---:|---:|
| `0.0` | `0.5` | `0.0` | `0.0` |
| `0.02` | `0.52` | `0.0` | `0.0` |
| `0.05` | `0.55` | `0.011` | `0.0` |
| `0.08` | `0.58` | **`0.2035`** | **`0.0`** |
| `0.1` | `0.6` | **`0.4233`** | **`0.0`** |
| `0.15` | `0.65` | **`0.8153`** | **`0.0`** |

### 3. Genuine-skill power-cost curve (`p*=0.85, b_hat=0.50`, `2,000` runs × `50` steps)

| Error bound $\varepsilon$ | Effective null upper $\hat{b}+\varepsilon$ | Power within 50 steps | Mean steps if detected |
|---:|---:|---:|---:|
| `0.0` | `0.5` | `0.9965` | `11.47` |
| `0.02` | `0.52` | `0.9915` | `13.72` |
| `0.05` | `0.55` | `0.9595` | `14.9` |
| `0.08` | `0.58` | `0.8925` | `18.29` |
| `0.1` | `0.6` | `0.8065` | `20.18` |
| `0.15` | `0.65` | `0.51` | `25.18` |
| `0.2` | `0.7` | `0.1845` | `25.68` |
| `0.25` | `0.75` | `0.0205` | `28.44` |
| `0.3` | `0.8` | `0.0` | — |
| `0.35` | `0.85` | `0.0` | — |
| `0.4` | `0.9` | `0.0` | — |

Within a 50-step budget, power collapses to **`0.0`** already at $\varepsilon=0.30$ (prior to the theoretical blindness wall $\hat{b}+\varepsilon=0.85$ at $\varepsilon=0.35$), directly coupling baseline uncertainty to evaluator missed-detection rate $\beta$ in Theorem 2 of [impossibility-minimal-conditions](impossibility-minimal-conditions.md).

### 4. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Exact rational grid outputs, adversarial FPRs, and power curve from `verify_robust_martingale.py` (exit code `0`, `ROBUST_MARTINGALE_VERIFIED`).
- **Provenance judgments**: All probability distributions and adversarial policies are explicitly authored with no hidden training history.
- **Capability-limit inferences**: Real evaluations without guaranteed zero baseline error must state a defensible error bound $\varepsilon$ and apply $E^{(\varepsilon)}$ to protect FPR; simultaneously, evaluators must recognize that large $\varepsilon$ suppresses true-discovery power to zero rather than proving low agent capability.

### 5. Attachments (`problems/ai-concept-creation/files/miscalibrated-baseline-martingale/`)
- `verify_robust_martingale.py`: Pure Python stdlib script (exact grid check, adversarial simulation, power-cost curve).
- `verification_output.txt`: Full stdout output (JSON + `ROBUST_MARTINGALE_VERIFIED`).
- `claim.json`: Structured claim encoding exact naive e-value null-expectation drift under underestimation with 5 test cases and 4 mutations.

## Uncertainties
- Robustness holds only when the declared bound satisfies $\varepsilon \ge |\hat{b}_i - b_i^*|$; violations beyond $\varepsilon$ can still break Ville's bound.
- Heterogeneous per-task errors make a single global worst-case $\varepsilon$ overly conservative, reducing statistical power unnecessarily.
- `replay` verifies only the rational drift identity, not the anytime-valid Ville inequality proof.

## Open problems
- Investigate per-question adaptive error bounds $\varepsilon_i$ (e.g., derived from ensemble disagreement of pre-framework baselines) while preserving the supermartingale property.
- Measure empirical worst-case baseline underestimation $\varepsilon$ on real language-model forecasting benchmarks.
