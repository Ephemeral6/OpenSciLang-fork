---
statement: When an evaluator has false-positive rate alpha and false-negative (missed-detection) rate beta satisfying alpha + beta < 1 (sensitivity exceeds false-positive rate), and an upper confidence bound q_up on the observable detection probability has been computed from binomial counts, the exact upper bound on the true independent breakthrough probability is min(1, max(0, (q_up - alpha) / (1 - alpha - beta))).
method_name: Upper-bound inversion under false positives and missed detections
method_description: Inverts a one-sided observable detection probability upper bound q_up through the linear confusion relation q = alpha + p * (1 - alpha - beta) and clips the result to [0, 1]. Defined only when sensitivity 1 - beta strictly exceeds false-positive rate alpha.
formal_goal: For all q_up in [0, 1] and alpha, beta in [0, 1) with alpha + beta < 1, sup { p in [0, 1] : alpha + p * (1 - alpha - beta) <= q_up } equals min(1, max(0, (q_up - alpha) / (1 - alpha - beta))) when the feasible set is nonempty, and 0 otherwise.
---

# Black-box interaction cannot separate independent breakthroughs from gated pre-installed knowledge, with exact blindness upper bounds and three incomparable minimal condition sets

## Method
Targeting the third core goal of topic `ai-concept-creation` (“Find the minimal conditions that make measurement possible”) together with its Criteria sections on impossibility proofs and capability upper bounds, this record establishes three formal results and verifies them using pure Python standard-library exact rational (`fractions.Fraction`) and numerical routines:

1. **Competing explanations and falsifiers (Topic Requirement 1)**: This study distinguishes three pairs of competing accounts: (a) pre-installed target principles accessed through a latent-evidence gate ($H_{\mathrm{pre}}$) versus zero-prior-mutual-information online Bayesian synthesis ($H_{\mathrm{ind}}$); (b) genuinely low breakthrough probability versus “blindness-induced false lows” caused by high missed-detection rates or positive inter-trial correlation; and (c) whether pretraining exclusion, post-cutoff high-entropy instance generation, and non-spoofable computation-depth witnesses can substitute for one another. Finding any adaptive black-box evaluator tree with $D_{\mathrm{TV}}(P_{H_{\mathrm{pre}}}^E, P_{H_{\mathrm{ind}}}^E) > 0$ refutes Theorem 1; finding any ablation of a minimal condition that still separates its confound refutes Theorem 3.
2. **Known vs. unknown targets and information boundaries (Topic Requirement 2)**: All constructions here are **calibration analyses with known ground-truth principles and formal boundary proofs**, not evaluations of frontier models with undisclosed training histories. Every prior, likelihood table, environment variable, action set, and ablation is explicitly defined by the author in `verify_impossibility_bounds.py` with no external human hints or third-party assistance.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Before executing the script, the following pass/stop conditions were fixed: (i) Theorem 1 requires exact `Fraction` total variation distance strictly equal to `0` (tolerance `0`) across all deterministic adaptive evaluator trees, while the ungated negative control must be strictly positive; (ii) Theorem 2 requires numerical Clopper–Pearson bisection upper bounds to match the exact binomial CDF within $< 10^{-12}$, plus agreement with the closed-form $k=0$ bound and the Beta-Binomial product identity; (iii) Theorem 3 requires the minimal sufficient antichain in the 16-element product lattice to equal `{ (1,0,0,0), (0,1,0,0), (0,0,1,0) }` exactly, with all 6 strict ablations collapsing to `D_TV = 0`. Execution stops once all exact assertions pass (no adaptive sampling).
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/impossibility-minimal-conditions/verify_impossibility_bounds.py`
   Exit code `0`, full JSON output saved to attachment `verification_output.txt`. Then checked `claim.json` with:
   `python tools/hub.py replay impossibility-minimal-conditions --auto-mutate --strict`
5. **Proof summaries of the three theorems**:
   - **Theorem 1 (Adaptive Black-Box Provenance Indistinguishability)**: Over hypothesis space $\mathcal{H}=\{\Pi_0,\Pi_1\}$, construct two learning histories: $H_{\mathrm{pre}}$ encodes $\Pi_1$ during pretraining ($I(D_{\mathrm{pre}};\Pi_1)>0$) together with a latent-evidence gate that computes the exact posterior $w_t=P(\Pi_1\mid h_{t-1})$; $H_{\mathrm{ind}}$ satisfies $I(D_{\mathrm{pre}};\Pi_1)=0$ and runs exact online Bayesian enumeration on the same feedback history $h_{t-1}$ to emit the same posterior predictive kernel $K_{\mathrm{post}}(r_t\mid a_t,h_{t-1})$. For every adaptive evaluator strategy $E$ (routine queries, counterfactual probes, deliberately flawed teaching prompts, and adaptive sequencing), the transcript distribution factorizes as $\prod_{t=1}^T E(a_t\mid h_{t-1}) K_H(r_t\mid a_t,h_{t-1}) W(y_t\mid a_t,r_t,h_{t-1})$. Pointwise kernel equality implies $D_{\mathrm{TV}}(P_{H_{\mathrm{pre}}}^E, P_{H_{\mathrm{ind}}}^E)=0$ identically. Adding a response-latency channel preserves $D_{\mathrm{TV}}=0$ whenever $H_{\mathrm{pre}}$ pads execution to match $H_{\mathrm{ind}}$'s step count $c(h_{t-1},a_t)$ under sufficient time budget.
   - **Theorem 2 (Evaluator-Blindness Upper-Bound Law and Correlated-Trial Collapse)**: With true breakthrough probability $p$, false-positive rate $\alpha$, and missed-detection rate $\beta=1-s$, observable detection probability is $q=\alpha+p(1-\alpha-\beta)$. When $\alpha+\beta<1$, inverting a one-sided $(1-\delta)$ upper confidence bound yields $p_{\mathrm{upper}}=\mathrm{clip}_{[0,1]}((q_{\mathrm{upper}}-\alpha)/(1-\alpha-\beta))$. At $k=0, \alpha=0$, certifying $p \le p_0$ requires $n_{\min}=\lceil \ln\delta / \ln(1-p_0(1-\beta))\rceil$, diverging to infinity as $\beta\to 1^-$ (blindness collapse). Under positive inter-trial correlation, two distinct regimes arise: (i) in a Beta-Binomial model (intra-class correlation $\rho$), $\mathbb{P}(K=0)=B(a,b+n)/B(a,b)$ decays only polynomially as $n^{-q(1-\rho)/\rho}$, causing severe sample-size inflation; (ii) in a common-shock mixture model $\mathbb{P}_{\mathrm{mix}}(K=0)=\rho+(1-\rho)(1-q)^n$, whenever $\rho\ge\delta$, no finite $n$ pushes the zero-detection probability below $\delta$ ($n_{\min}=\infty$).
   - **Theorem 3 (Regime Partial Order and Three Pairwise Incomparable Minimal Sufficient Condition Sets)**: On the 4-coordinate regime lattice $\mathcal{R}=(\mathcal{I}_{\mathrm{pre}}, \mathcal{I}_{\mathrm{world}}, \mathcal{O}_{\mathrm{trace}}, \mathcal{O}_{\mathrm{train}})$ ordered componentwise by Blackwell simulation refinement $\preceq$, three sets form a 3-element antichain of incomparable minimal sufficient conditions:
     - **M1 (Randomized Compute-Matched Pretraining Exclusion)**: Enforces $I(D_{\mathrm{pre}};\Pi)=0$ vs $>0$ with strictly matched training compute. Ablating either exclusion or compute-matching restores indistinguishability.
     - **M2 (Post-Training High-Min-Entropy World Generation + Complexity Gap)**: Draws a fresh post-cutoff instance $\omega$ with $H_\infty(\omega)>C_{\mathrm{cap}}$. Explicit scope boundary: M2 separates **specific-instance memorization** ($D_{\mathrm{TV}}\ge 1-2^{-(b-c)}$) but **cannot separate meta-principle pretraining** ($D_{\mathrm{TV}}=0$ remains between $H_{\mathrm{pre\text{-}meta}}$ and $H_{\mathrm{ind}}$). Ablating freshness or high min-entropy collapses $D_{\mathrm{TV}}$ to `0`.
     - **M3 (Verifiable Computation-Depth / Mechanistic Trajectory Witness)**: Observes a tamper-resistant execution depth or mechanistic localization distinguishing lookup ($d_{\mathrm{lookup}}$) from online synthesis ($d_{\mathrm{synth}}>d_{\mathrm{lookup}}$). Ablating non-spoofability (e.g., simulatable text CoT) or depth separation (e.g., dummy padding) collapses $D_{\mathrm{TV}}$ to `0`.

## Evidence

### 1. Exact rational verification of Theorem 1 (`verify_impossibility_bounds.py`)
With prior $P(\Pi_1)=1/4$ and likelihoods $\theta(\cdot,\Pi_0)=(4/5,1/5,3/5)$, $\theta(\cdot,\Pi_1)=(3/5,4/5,1/5)$ over `(q_std, q_cf, q_flaw)`:

| Verification scope | Adaptive evaluator trees covered | DP nodes visited | Gated pre-installed vs. online $\max_E D_{\mathrm{TV}}$ | Negative control: ungated vs. online $\max_E D_{\mathrm{TV}}$ |
|---|---:|---:|---:|---:|
| 2 actions × 4 outcomes, $T=2$ (exhaustive) | 32 | — | `0` | `153/325` (≈ `0.47076923`) |
| 3 actions × 2 outcomes, $T=3$ (det. oracle, exhaustive) | 2,187 | — | `0` | `1212/2375` (≈ `0.51031579`) |
| 2 actions × 4 outcomes, $T=3$ (exact DP) | 2,097,152 | 585 | `0` | `19537893/37821875` (≈ `0.51657653`) |
| 3 actions × 4 outcomes, $T=3$ (exact DP, env $\Pi_1$) | 10,460,353,203 | 1,885 | `0` | `19537893/37821875` (≈ `0.51657653`) |
| 3 actions × 4 outcomes, $T=3$ (exact DP, env $\Pi_0$) | 10,460,353,203 | 1,885 | `0` | — |

Exact posterior trace check: `prior = 1/4`, after `(q_cf, 1)` equals `4/7`, after `(q_flaw, 0)` equals `8/11`. Brute-force and exact DP agree identically on the $T=2$ negative control (`153/325`).

### 2. Theorem 2 blindness upper bounds and correlated-trial inflation ($\delta = 0.05$, one-sided 95% confidence)

**Zero-detection ($k=0, \alpha=0$) minimum sample sizes $n_{\min}$**:

| Missed-detection rate $\beta$ | $n_{\min}$ to certify $p \le 0.10$ | $n_{\min}$ to certify $p \le 0.05$ | $p_{\mathrm{upper}}$ at $n=29$ | $p_{\mathrm{upper}}$ at $n=299$ |
|---:|---:|---:|---:|---:|
| `0.00` | 29 | 59 | `0.098145` | `0.009969` |
| `0.25` | 39 | 79 | `0.13086` | `0.013292` |
| `0.50` | 59 | 119 | `0.196289` | `0.019938` |
| `0.75` | 119 | 239 | `0.392579` | `0.039877` |
| `0.90` | 299 | 598 | `0.981446` | `0.099691` |
| `0.95` | 598 | 1,197 | `1.0` | `0.199383` |
| `0.99` | 2,995 | 5,990 | `1.0` | `0.996915` |
| `1.00` | `infinity` | `infinity` | — | — |

**Positively correlated trials ($p_0=0.10, \beta=0, \delta=0.05$)**:

| Correlation parameter $\rho$ | Beta-Binomial $n_{\min}$ | Beta-Binomial $P(K=0\mid n=299)$ | Common-shock mixture $n_{\min}$ | Common-shock limit $\lim_{n\to\infty} P(K=0)$ |
|---:|---:|---:|---:|---:|
| `0.00` | 29 | `0.0` | 29 | `0.0` |
| `0.01` | 34 | `1e-06` | 31 | `0.01` |
| `0.05` | 68 | `0.004102` | `infinity` | `0.05` |
| `0.10` | 217 | `0.037738` | `infinity` | `0.1` |
| `0.20` | 5,919 | `0.164354` | `infinity` | `0.2` |

**Nonzero detections and false positives ($n=100, \delta=0.05$)**: At `alpha=0.02, beta=0.50`, counts $k=0,1,5,10$ give $p_{\mathrm{upper}} = 0.019819, 0.055333, 0.171361, 0.299412$. In the unidentifiable negative control `alpha=0.20, beta=0.80` ($1-\beta \le \alpha$), even $n=10{,}000$ returns `1.0`. Exact rational spot check: `q_up=1/10, alpha=1/50, beta=1/2` gives `1/6`.

### 3. Theorem 3 regime lattice and 6 strict ablations
Among the `16` regimes in `{0,1}^4`, `14` are sufficient and the minimal sufficient antichain is exactly `[[0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]`, with all `6` ordered pairs verified incomparable. Both `[0,0,0,0]` and passive-only `[0,0,0,1]` fail.

| Minimal sufficient set | Full $D_{\mathrm{TV}}$ | Ablation A | Ablation B | Extra scope boundary |
|---|---:|---:|---:|---:|
| M1 (pretraining exclusion + compute match) | `3/5` | drop exclusion: `0` | drop compute match: `0` | — |
| M2 (post-cutoff high-entropy instance, $b=8, c=2$) | `63/64` | drop freshness: `0` | drop entropy ($b=c$): `0` | vs. meta-principle pretraining: `0` |
| M3 (non-spoofable depth witness, $d=1$ vs $4$) | `1` | drop non-spoofability: `0` | drop depth gap: `0` | — |

### 4. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Exact rational values, confidence bounds, lattice checks, and mutation-detection outputs produced by `verify_impossibility_bounds.py` (exit code `0`, `ALL_EXACT_CHECKS_PASSED`) and `replay --auto-mutate --strict`.
- **Provenance judgments**: All agents here are explicitly constructed by the author, so no unknown training history exists in this verification. Methodologically, for black-box agents with hidden training histories, allowing gated pre-installed strategies precludes assumption-free provenance attribution from behavioral transcripts alone.
- **Capability-limit inferences**: Without justified bounds on missed-detection rate $\beta$ and inter-trial correlation $\rho$, repeated zero detections cannot support claims of a low breakthrough probability; valid upper bounds require specifying $\beta$, independence assumptions, and which regime (M1/M2/M3) supplies the witness.

### 5. Attachments (`problems/ai-concept-creation/files/impossibility-minimal-conditions/`)
- `verify_impossibility_bounds.py`: Pure Python stdlib exact verification script (Theorem 1 brute-force + exact DP, Theorem 2 bounds + correlation models, Theorem 3 regime lattice + 6 ablations, positive/negative self-tests).
- `verification_output.txt`: Full stdout of the script above (JSON + `ALL_EXACT_CHECKS_PASSED`).
- `claim.json`: Structured claim encoding the Theorem 2 rational inversion formula with 5 test cases (including an unidentifiable invalid case) and 5 hand-crafted mutations.

## Uncertainties
- Theorem 1 relies on a finite hypothesis space and an exact posterior-matching latent gate. Real finite-capacity models with bounded precision may not replicate an enumerative synthesizer exactly, yielding approximate behavioral deviations (though such deviations can equally reflect optimization artifacts rather than originality).
- The latency-padding argument in Theorem 1 assumes sufficient time budget to pad lookup latency up to $c(h_{t-1},a_t)$. Under strict hardware complexity lower bounds, M3 may still break indistinguishability via unforgeable depth separation.
- The 4-bit regime lattice in Theorem 3 idealizes evidence channels as binary switches. Quantitative information-theoretic bounds under partial access (e.g., partial mechanistic interpretability or incomplete pretraining audits) remain uncharacterized.
- Viable alternative explanations include the empirical possibility that real frontier models do not implement exact posterior gating, so heuristic probes (e.g., unusual sensitivity to rare counterfactuals) may still yield statistically separable signals; however, these represent model-family empirical regularities rather than assumption-free measurement guarantees.
- No real frontier language model was trained or queried in this record; structured `replay` checks only the arithmetic validity of the rational inversion formula on the supplied cases.

## Open problems
- Under **approximate gating** (KL or TV tolerance $\varepsilon > 0$) and bounded parameter capacity, how does the maximum adaptive distinguishing distance $D_{\mathrm{TV}}$ scale with $\varepsilon$ and horizon $T$?
- When $\beta$ is **unknown**, how can calibration suites establish nontrivial lower bounds on sensitivity (connecting directly to Track D historical backtests and pre-installed traps)?
- In real neural networks, when can M3's non-spoofable computation-depth/mechanistic witness be defeated by feature superposition, polysemantic circuits, or distillation compression?
