# Guttman CR alone is fooled by partial orders; double dissociations and Loevinger's H separate scales

## Method
Addressing the foundational question inside Goal 3 of topic `ai-concept-creation` (“Does cognition develop in levels, or do different abilities change continuously along dimensions that admit no common scale?”), this record generates four ground-truth populations (`N = 400` agents × `K = 8` tasks spanning four capability types) and evaluates which diagnostics separate cumulative hierarchies, 1D continuous ability, width-2 partial orders, and orthogonal multidimensional capabilities.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Compares four generative hypotheses: `M_guttman` (discrete cumulative levels with 3% slip/guess noise), `M_rasch_1d` (single continuous latent ability), `M_multidim` (two orthogonal continuous dimensions admitting no common scale), and `M_poset` (root branching into two incomparable branches `B1`/`B2` reconverging at an apex). If mean scores separated these structures, or if Guttman `CR >= 0.90` alone rejected `M_poset`, the diagnostic conclusion would be refuted.
2. **Known targets and information boundaries (Topic Requirement 2)**: All four populations are **synthetic calibration simulations with known ground-truth mechanisms**, probing diagnostic power rather than claiming empirical facts about humans or frontier models. Seeds (`202605 + idx * 17`) and generative equations are fully disclosed in `cognitive_levels_vs_continuum.py` with no external hints or third-party tools.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Fixed assertions required: (i) both `M_guttman` and `M_rasch_1d` satisfy single-scale criteria (`CR >= 0.90`, `DD = 0`, `min_H >= 0.50`); (ii) `M_multidim` yields `>= 12` double-dissociation pairs and `lambda_2 / lambda_1 >= 0.70`; (iii) `M_poset` maintains `CR >= 0.90` while showing `>= 4` double-dissociation pairs; (iv) mean-score gap between `M_guttman` and `M_multidim` stays `<= 0.10`. Exact rational controls: perfect Guttman `CR = 1` and checkerboard anti-scale `H = -1`. Stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/cognitive-levels-vs-continuum/cognitive_levels_vs_continuum.py`
   Exit code `0`, stdout saved as `verification_output.txt`.
5. **Link to prior records**: Connects methodologically to the incomparable regime antichain (partial order rather than total order) in [impossibility-minimal-conditions](impossibility-minimal-conditions.md) and reinforces the single-aggregate-score blind spot shown in [indicator-counterexamples](indicator-counterexamples.md).

## Evidence

### Diagnostic comparison across four ground-truth populations (`N=400`, `K=8`)

| Generative mechanism | Mean score | Guttman `CR` | Min Loevinger's `H` | Min $\phi$ corr | Double dissociations (`DD`) | $\lambda_1$ | $\lambda_2$ | $\lambda_2/\lambda_1$ | Diagnosed structure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M_guttman` (discrete hierarchy) | `0.5109` | **`0.9734`** | **`0.6087`** | `0.1921` | **`0`** | `4.5864` | `1.4541` | `0.3171` | `SINGLE_SCALE_HIERARCHY` |
| `M_rasch_1d` (1D continuous) | `0.5056` | **`0.9563`** | **`0.6077`** | `0.1955` | **`0`** | `4.1406` | `1.1885` | `0.287` | `SINGLE_SCALE_HIERARCHY` |
| `M_poset` (2-branch partial order) | `0.4725` | **`0.9378`** | **`0.1213`** | `0.1207` | **`4`** | `3.8042` | `1.6159` | `0.4248` | **`INCOMPARABLE_POSET_FOOLS_CR`** |
| `M_multidim` (2D orthogonal) | `0.4234` | **`0.8094`** | **`-0.1033`** | `-0.0888` | **`12`** | `2.9623` | `2.6321` | **`0.8885`** | `INCOMPARABLE_MULTIDIM` |

Exact rational controls: `perfect_guttman_CR = 1`, `checkerboard_anti_scale_H = -1`. Mean-score gap between `M_guttman` and `M_multidim` is only **`0.0875`**.

Key findings:
1. **Mean score fails**: All four structurally distinct populations sit close together in overall mean score (`0.4234–0.5109`).
2. **Guttman `CR >= 0.90` alone is fooled by partial orders**: The width-2 poset `M_poset` still achieves **`CR = 0.9378`**, yet exhibits `4` double dissociations across its incomparable branches `(2,3)` and `(4,5)` (e.g., pair `(2,4)` has `P(1,0)=0.215, P(0,1)=0.207`), with minimum `Loevinger's H` dropping to `0.1213`.
3. **Blind spot between discrete jumps and 1D continuum**: `M_guttman` and `M_rasch_1d` look nearly identical on `CR`, `min_H`, `DD`, and $\lambda_2/\lambda_1$. **Ordering diagnostics on binary pass/fail matrices cannot alone distinguish discrete cognitive stages from a smooth 1D latent continuum**; separating those requires testing multimodality or sharp transition curvature of latent score distributions.

### Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Exact diagnostic statistics, double-dissociation examples, and rational controls output by `cognitive_levels_vs_continuum.py` (exit code `0`, `COGNITIVE_LEVELS_VS_CONTINUUM_VERIFIED`).
- **Provenance judgments**: All four populations are explicitly synthesized with no hidden training history.
- **Capability-limit inferences**: Assessing whether cognition forms a single hierarchy requires combining `CR + double dissociations + Loevinger's H` (alongside eigenvalue ratio $\lambda_2/\lambda_1$). Substantial double dissociations indicate that a single leaderboard should be replaced by partial-order or multidimensional profiles.

### Attachments (`problems/ai-concept-creation/files/cognitive-levels-vs-continuum/`)
- `cognitive_levels_vs_continuum.py`: Pure Python stdlib generator and diagnostic script (`CR`, `Loevinger's H`, double-dissociation count, power-iteration eigenvalues).
- `verification_output.txt`: Full stdout output (JSON + `COGNITIVE_LEVELS_VS_CONTINUUM_VERIFIED`).

## Uncertainties
- The double-dissociation cutoff (`P(1,0), P(0,1) >= 0.15`) and population size (`N=400`) are heuristic choices; small real cohorts (e.g., a dozen model checkpoints) have lower statistical power and require exact binomial or McNemar tests.
- Correlations use binary `phi` rather than tetrachoric correlation, which can attenuate true latent correlations under extreme task difficulty skew.
- As noted in Finding 3, latent-class vs. continuous-IRT model selection to separate `M_guttman` from `M_rasch_1d` is not yet implemented here.

## Open problems
- Apply this diagnostic battery to public cross-model benchmark matrices spanning mastery, retrieval, composition, and independent discovery to test empirically whether frontier AI exhibits a single hierarchy, partial order, or orthogonal dimensions.
- Add latent-class (LCM) vs. continuous-IRT AIC/BIC comparisons specifically targeting discrete stage jumps vs. smooth 1D scaling.
