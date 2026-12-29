# Unimodal 1PL mistakes a steep bimodal continuum for discrete levels 50% of the time; bimodal baseline cuts FP to 0%

## Method
As a stress-test follow-up to [cognitive-levels-vs-continuum](cognitive-levels-vs-continuum.md), this record tests a critical methodological hazard: **when comparing a discrete Guttman step model against a smooth continuous model, does a unimodal 1PL Rasch baseline mistake a bimodal smooth continuum (e.g., two clusters of model scales) for discrete cognitive levels — and does adding a smooth bimodal baseline eliminate those false positives?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *Unimodal baseline suffices*: held-out `ΔLL` against unimodal 1PL Rasch will not mistake bimodal smooth continua for discrete steps; (b) *Bimodality confounding trap*: a unimodal Gaussian 1PL baseline incurs severe false positives on steep bimodal continua, whereas adding just `2` extra parameters (component separation `mu_sep` and mixture weight `w1`) drives false positives to zero without sacrificing recall on heterogeneous-error discrete levels.
2. **Known targets and information boundaries (topic requirement 2)**: All 4 binary response populations are **known-generator synthetic calibrations** ($K=8$ items, `N=400` train + `N=400` held-out, `16` independent seeds), with no undisclosed model training histories.
3. **Pre-registered models and execution (topic requirement 3)**:
   - `M_guttman_het`: discrete levels $L\in\{0..8\}$ with heterogeneous item errors $\varepsilon_j$ spaced across `[0.02, 0.12]`;
   - `M_bimodal_1d`: smooth 1D bimodal continuum (50% $\mathcal{N}(-1.5, 0.5^2)$ + 50% $\mathcal{N}(+1.5, 0.5^2)$), slope $a=2.5$;
   - `M_bimodal_steep`: steep bimodal stress test (same mixture prior, slope $a=4.0$);
   - `M_rasch_2pl`: smooth unimodal 1D continuum with heterogeneous item slopes $a_j$ spaced across `[1.5, 4.0]`.
   For each seed, compare held-out log-likelihood of exact-EM `Guttman` (`K+1=9` params) against **unimodal 1PL Rasch** (41-pt Gauss-Hermite, `9` params) and **bimodal smooth 1PL** (`11` params); `ΔLL > 0` predicts discrete levels. Items are ordered strictly on training-split means. Command: `python -u levels_stress_controls.py` (`27.41 s` CPU, exit code `0`).

## Evidence

### 1. Held-out log-likelihood comparison across 4 stress-test generators (`N=400` train / `N=400` held-out, `16` seeds each)

| True generator | Mean `ΔLL (Gutt−1PL)` ± SD | Frac Guttman beats 1PL | Mean `ΔLL (Gutt−bimodal)` ± SD | Frac Guttman beats bimodal |
|---|---:|---:|---:|---:|
| `M_guttman_het` (het-error discrete) | **`+75.046 ± 19.118`** | **`1.0000`** (`16/16` correct) | **`+73.502 ± 20.485`** | **`1.0000`** (`16/16` correct) |
| `M_bimodal_1d` (bimodal, $a=2.5$) | `-32.053 ± 8.361` | `0.0000` | `-74.632 ± 10.059` | `0.0000` |
| **`M_bimodal_steep` (bimodal, $a=4.0$)** | **`-1.757 ± 9.484`** | **`0.5000` (`8/16` FP!)** | **`-46.072 ± 10.906`** | **`0.0000` (`0/16` FP!)** |
| `M_rasch_2pl` (het-slope smooth) | `-52.394 ± 9.142` | `0.0000` | `-57.924 ± 8.224` | `0.0000` |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations (supporting hypothesis (b))**:
  1. On `M_bimodal_steep` ($a=4.0$), the unimodal 1PL baseline collapses to **`-1.757 ± 9.484`**, falsely classifying **`8/16` (`50.0%`)** of seeds as discrete Guttman levels.
  2. Adding the 2-parameter smooth bimodal baseline widens the gap to **`-46.072 ± 10.906`**, slashing false positives from **`50.0%` to `0.0%` (`0/16`)**.
  3. Crucially, the bimodal baseline **does not mask true discrete steps**: `M_guttman_het` still beats it by **`+73.502 ± 20.485`** (`16/16 = 100.0%`), while `M_bimodal_1d` and `M_rasch_2pl` stay at `0.0%` false positives.
- **Provenance judgments**: All four matrices come from explicit synthetic generators with strict train/test separation.
- **Capability-limit inferences**: Real cross-model evaluation cohorts mix checkpoints from distinct scales and labs — naturally producing **bimodal or multimodal continua**. Therefore, **beating a unimodal Gaussian IRT baseline never suffices to claim discrete cognitive stages**; evaluations must include bimodal/multimodal smooth competitors alongside double-dissociation counts (`DD`).

### 3. Attachments (`problems/ai-concept-creation/files/levels-bimodal-stress-test/`)
- `levels_stress_controls.py`: Stress-test generator, exact EM, and unimodal/bimodal 41-pt Gauss-Hermite IRT fitting script.
- `verification_output.txt`: Complete UTF-8 JSON summary and completion marker (`elapsed_s = 27.41`, exit code `0`).

## Uncertainties
- **Fixed component SD (`0.6`) in bimodal baseline**: Real multimodal continua may have `3+` clusters or unequal variances, calling for free-variance `M`-component mixture IRT selected by cross-validation.
- **Fixed `N=400`, `K=8`**: Smaller cohorts (`N=50–100`) or ultra-steep slopes ($a=8.0$) may reintroduce overlap between bimodal smooth and discrete models.
- **Synthetic data only**: No real checkpoint trajectories were evaluated here.

## Open problems
- Test `M=3` multimodal smooth continua and steep $a=8.0$ bimodal baselines alongside `200+` real open-weight model checkpoints to map the full held-out likelihood phase diagram across discrete, unimodal, and multimodal structures.
