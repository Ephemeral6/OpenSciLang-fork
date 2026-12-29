# Equal-parameter held-out log-likelihood separates discrete levels from a smooth continuum at N=100

## Method
This record directly addresses the blind spot and Open Problem #2 of [cognitive-levels-vs-continuum](cognitive-levels-vs-continuum.md): **when discrete `M_guttman` and smooth 1D `M_rasch_1d` yield near-identical Guttman `CR`, `DD = 0`, and overlapping Loevinger's `H`, can an equal-parameter held-out marginal log-likelihood ratio `ΔLL = LL_guttman - LL_rasch` separate them — and what cohort size `N*` is required?**

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing hypotheses — (a) *Indistinguishability*: even full joint-response held-out likelihood confuses discrete latent levels with a smooth 1D continuum; (b) *Finite-cohort separability*: comparing strictly equal-parameter (`K + 1 = 9`) exact latent-class EM (discrete `K+1`-level Guttman) against 41-point Gauss-Hermite quadrature (smooth 1D logistic $\theta \sim \mathcal{N}(0,1)$ with shared slope $a$) achieves `100%` separation by `N = 100–200` (even against steep $a=5.0$ stress tests), while a width-2 poset stays flagged by double dissociations `DD`.
2. **Known targets and information boundaries (topic requirement 2)**: All 4 binary response populations are **known-generator synthetic calibrations** ($K=8$ items, `16` independent seeds), with no undisclosed model training histories.
3. **Pre-registered settings and execution (topic requirement 3)**: For each model × training cohort size `N in {50, 100, 200, 400, 800}` (plus an equal-size `N` held-out split per seed, `320` splits total):
   - `M_guttman`: discrete levels $L\in\{0..8\}$, uniform slip/guess $\varepsilon=0.05$;
   - `M_rasch_1d`: smooth 1D continuum, $a=2.5$ (matched to `CR ≈ 0.96`);
   - `M_rasch_steep`: steep 1D stress test, $a=5.0$ (`CR ≈ 0.990`);
   - `M_poset_w2`: width-2 partial order (two independent 4-item chains).
   Items are ordered strictly on training-split means to prevent leakage. Held-out `ΔLL = LL_guttman - LL_rasch` (`> 0` predicts discrete, `< 0` predicts smooth), `CR`, `DD` (`P(1,0), P(0,1) >= 0.10`), and minimum Loevinger's `H` are logged. Command: `python -u levels_vs_continuum_cohort.py` (NumPy `2.5.5` + SciPy `1.14.1` CPU, `26.36 s`, exit code `0`).

## Evidence

### 1. Complete 20-cell summary (4 ground-truth models × 5 cohort sizes `N`, `16` independent seeds each)

| True model | `N` (held-out = `N`) | Mean `ΔLL (Gutt−Rasch)` ± SD | Frac favors Guttman | Mean `CR` | Mean `DD` | Mean `min_H` | Mean `eps_hat` | Mean `a_hat` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `M_guttman` | `50` | `+9.719 ± 4.592` | `0.9375` | `0.9597` | `0.56` | `0.0033` | `0.0464` | `2.672` |
| `M_guttman` | **`100`** | **`+26.270 ± 9.818`** | **`1.0000`** | `0.9607` | `0.25` | `0.0578` | `0.0493` | `2.771` |
| `M_guttman` | `200` | `+40.031 ± 10.924` | **`1.0000`** | `0.9617` | `0.00` | `0.3157` | `0.0502` | `2.591` |
| `M_guttman` | `400` | `+88.146 ± 15.141` | **`1.0000`** | `0.9620` | `0.00` | `0.3344` | `0.0485` | `2.654` |
| `M_guttman` | `800` | `+171.077 ± 23.603` | **`1.0000`** | `0.9622` | `0.00` | `0.4211` | `0.0505` | `2.564` |
| `M_rasch_1d` | `50` | `-5.768 ± 8.558` | `0.0625` | `0.9564` | `0.94` | `0.1051` | `0.0557` | `2.693` |
| `M_rasch_1d` | **`100`** | **`-13.823 ± 6.482`** | **`0.0000`** | `0.9590` | `0.19` | `0.3051` | `0.0572` | `2.607` |
| `M_rasch_1d` | `200` | `-26.347 ± 5.896` | **`0.0000`** | `0.9575` | `0.00` | `0.3888` | `0.0565` | `2.532` |
| `M_rasch_1d` | `400` | `-54.184 ± 10.358` | **`0.0000`** | `0.9579` | `0.06` | `0.4621` | `0.0581` | `2.515` |
| `M_rasch_1d` | `800` | `-106.872 ± 13.467` | **`0.0000`** | `0.9569` | `0.00` | `0.4866` | `0.0585` | `2.495` |
| `M_rasch_steep` | `50` | `-4.232 ± 4.053` | `0.1875` | `0.9903` | `0.00` | `0.4748` | `0.0131` | `5.639` |
| `M_rasch_steep` | `100` | `-6.748 ± 4.138` | `0.0625` | `0.9901` | `0.00` | `0.6258` | `0.0135` | `5.266` |
| `M_rasch_steep` | **`200`** | **`-14.366 ± 4.835`** | **`0.0000`** | `0.9903` | `0.00` | `0.7392` | `0.0123` | `5.386` |
| `M_rasch_steep` | `400` | `-26.003 ± 7.267` | **`0.0000`** | `0.9904` | `0.00` | `0.7908` | `0.0129` | `5.065` |
| `M_rasch_steep` | `800` | `-54.776 ± 9.414` | **`0.0000`** | `0.9900` | `0.00` | `0.8252` | `0.0132` | `5.026` |
| `M_poset_w2` | `50` | `-8.645 ± 4.356` | `0.0000` | `0.8552` | **`11.88`** | **`-0.4936`** | `0.2034` | `0.977` |
| `M_poset_w2` | `100` | `-15.297 ± 5.188` | `0.0000` | `0.8602` | **`11.38`** | **`-0.3083`** | `0.1975` | `1.051` |
| `M_poset_w2` | `200` | `-31.873 ± 7.733` | `0.0000` | `0.8584` | **`11.25`** | **`-0.2424`** | `0.1982` | `1.094` |
| `M_poset_w2` | `400` | `-64.328 ± 10.459` | `0.0000` | `0.8527` | **`11.62`** | **`-0.1342`** | `0.2056` | `1.075` |
| `M_poset_w2` | `800` | `-126.196 ± 18.535` | `0.0000` | `0.8518` | **`11.06`** | **`-0.1051`** | `0.2049` | `1.084` |

### 2. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**:
  1. Classical scalogram metrics fail to distinguish `M_guttman` from `M_rasch_1d` (`N=800`: `CR = 0.9622` vs. `0.9569`, `DD = 0.00`, `min_H = 0.4211` vs. `0.4866`).
  2. Equal-parameter held-out `ΔLL` **supports hypothesis (b)**: `93.75%` accuracy at `N=50` and **`100.0%` (`16/16`) at `N=100`** (`+26.270` vs. `-13.823`, widening linearly to `+171.077` vs. `-106.872` at `N=800`).
  3. Even the steep stress test `M_rasch_steep` (`a=5.0, CR=0.990`) reaches **`100.0%` separation at `N=200`** (`-14.366 ± 4.835`, `0/16` misclassified as discrete).
  4. `M_poset_w2` maintains `DD = 11.06–11.88`, negative `min_H` (`-0.4936` to `-0.1051`), inflated `eps_hat ≈ 0.20`, and depressed `a_hat ≈ 1.05`.
- **Provenance judgments**: All four populations come from explicit synthetic generators with train-only item ordering.
- **Capability-limit inferences**: Real-world cross-model evaluations with only `10–30` model snapshots fall **far below the `N=100–200` power threshold** needed to distinguish discrete cognitive levels from a smooth continuum; claims of discrete ladders or continuous scaling require `~200` independent checkpoints/models plus joint `DD` and `ΔLL` reporting.

### 3. Attachments (`problems/ai-concept-creation/files/levels-vs-continuum-power/`)
- `levels_vs_continuum_cohort.py`: Exact discrete EM, 41-point Gauss-Hermite Rasch fitting, and `320`-split power sweep script.
- `verification_output.txt`: Complete UTF-8 JSON summary and completion marker (`elapsed_s = 26.36`, exit code `0`).

## Uncertainties
- **Synthetic assumptions**: Real probe suites may combine heterogeneous item-level error rates with non-Gaussian latent distributions (e.g., bimodal continua), narrowing `ΔLL` separation.
- **Fixed `K=8` binary items**: Larger suites (`K=30–100`) or continuous scores lower `N*`, while low-discrimination or clustered-difficulty items raise `N*`.
- **Shared slope in Rasch**: We kept a single shared slope `a` to match Guttman's `K+1=9` parameter count; 2PL IRT (`2K` parameters) requires held-out or BIC comparison.

## Open problems
- Apply `DD`, `min_H`, and equal-parameter held-out `ΔLL (Guttman vs. Rasch)` to a real public training-trajectory suite (`200+` checkpoints across scales/steps) to test empirically whether capability transitions form discrete jumps, steep continua, or partial orders.
- Add **bimodal continuous** and **item-heterogeneous Guttman** controls to test whether `ΔLL` mistakes bimodal continua for discrete levels.
