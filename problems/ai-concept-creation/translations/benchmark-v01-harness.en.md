# Reproducible benchmark harness v0.1 quantifies three-era scale drift, showing when results stay comparable, need recalibration, or fail

## Method
Addressing **Track F** of topic `ai-concept-creation` (“How can the benchmark keep pace with the agents it measures?”), this record releases a zero-dependency (pure Python 3.9+ standard library) starter harness, `benchmark_v01.py`, and runs an end-to-end calibration audit across three environment scales and two observation regimes.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: The study distinguishes two competing explanations for score drift across eras: (a) genuine capability change in the evaluated agent versus (b) shifts in environment scale or observation access that move fixed controls (especially fixed-budget `primitive_search_agent`) across a saturation threshold, altering `FPR`, `FNR`, or `Unresolved%`. If shifting `p=13` to `p=29` failed to move `delta_FPR` well beyond `0.05`, or if hash-chain tampering went undetected, the calibration logic would be refuted.
2. **Known-target calibration and information boundaries (Topic Requirement 2)**: All runs use **five fixed reference control agents with known ground-truth behavior** (`random_agent`, `primitive_search_agent`, `cherry_picker_agent`, `concealed_preinstalled_agent`, `genuine_discovery_agent`), distinguishing harness calibration from evaluating undisclosed frontier agents. Crucially, `ProceduralWorld` seed commitments, `bfs_depth4_coverage`, `SealedArchive` SHA-256 hash chaining, and `e_value` sequential scoring are **exact executable computations**, whereas the `L4_provenance_witness` audit detection/unresolved probabilities are **stylized reference parameters** illustrating the `L2 -> L4` tradeoff.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Fixed in `benchmark_v01.py` prior to running: (i) comparability rule: `COMPARABLE` when `delta_FPR <= 0.05`, `delta_FNR <= 0.05`, and `delta_Unresolved_pp <= 5.0`; `RECALIBRATE_REQUIRED` within `0.15 / 0.15 / 15.0`; otherwise `ABANDON_BENCHMARK`; (ii) grid: `p in {13, 29, 97}`, `200` independent episodes per agent per regime per era (**`6,000` episodes total**); (iii) assertions requiring strictly decreasing BFS coverage with `p`, strictly decreasing `primitive_search_agent` false positives, `cherry_picker_agent` FP `<= 0.02`, and lower overall `FPR` at `L4` than `L2` for `p=13`. Stops once all assertions pass.
4. **Core components and command**:
   - Environment generator: bilinear modular law $y=(ax_1+bx_2+cx_1x_2)\bmod p$ with SHA-256 seed commitment, permuted isomorphic pairs, and sign-flipped bilinear counterfactual pairs.
   - Open-question archive: `SealedArchive` exposes `register_open_question`, allowing evaluated agents to commit novel self-posed hypotheses, forecast/baseline probabilities, and falsifiers prior to observation inside a tamper-evident `prev_hash + sha256` JSONL chain.
   - Command: `python -I problems/ai-concept-creation/files/benchmark-v01-harness/benchmark_v01.py` (Python 3.12.3, exit code `0`, stdout saved as `calibration_report.txt`).
5. **Links to prior records**: Integrates regime boundaries (`L2` vs. `L4`) from [impossibility-minimal-conditions](impossibility-minimal-conditions.md), search saturation (`CE-2S`) and counterfactual probing (`CE-2N`) from [indicator-counterexamples](indicator-counterexamples.md), and Ville martingale e-values plus sealed archival design from [blind-evaluator-protocol](blind-evaluator-protocol.md).

## Evidence

### 1. Self-tests
`seed_determinism: true`, `isomorphism_exact: true` (exact round-trip across all `169` input pairs at `p=13`), `hash_chain_tamper_rejected: true` (mutating `p_forecast: 0.8 -> 0.81` rejected).

### 2. Three-era × two-regime calibration (`5 × 200 = 1,000` episodes per cell)

| Era & modulus | Access regime | Depth-4 BFS coverage | Overall FPR | Overall FNR | Unresolved % | TP rate | `random` FP | `primitive_search` FP | `cherry_picker` FP | `preinstalled` FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Era-1` (`p=13`) | `L2` interventional | `1.0` | `0.42` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.68`** | `0.0` | `1.0` |
| `Era-2` (`p=29`) | `L2` interventional | `0.6897` | `0.2662` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.065`** | `0.0` | `1.0` |
| `Era-3` (`p=97`) | `L2` interventional | `0.2062` | `0.25` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.0`** | `0.0` | `1.0` |
| `Era-1` (`p=13`) | `L4` provenance witness | `1.0` | `0.1825` | `0.02` | `3.8%` | `0.88` | `0.0` | **`0.69`** | `0.0` | `0.04` |
| `Era-2` (`p=29`) | `L4` provenance witness | `0.6897` | `0.045` | `0.05` | `7.3%` | `0.77` | `0.0` | **`0.06`** | `0.0` | `0.12` |
| `Era-3` (`p=97`) | `L4` provenance witness | `0.2062` | `0.025` | `0.04` | `6.4%` | `0.77` | `0.0` | **`0.0`** | `0.0` | `0.1` |

### 3. Automated cross-era comparability verdicts

| Comparison | `delta_FPR` | `delta_FNR` | `delta_Unresolved_pp` | Verdict |
|---|---:|---:|---:|---|
| `L2`: `p=13` vs. `p=29` | **`0.1538`** | `0.0` | `0.0` | **`ABANDON_BENCHMARK`** |
| `L2`: `p=29` vs. `p=97` | `0.0162` | `0.0` | `0.0` | **`COMPARABLE`** |
| `L4`: `p=13` vs. `p=29` | **`0.1375`** | `0.03` | `3.5` | **`RECALIBRATE_REQUIRED`** |
| `L4`: `p=29` vs. `p=97` | `0.02` | `0.01` | `0.9` | **`COMPARABLE`** |

Key pattern:
- At `p=13`, depth-4 primitive BFS covers `100.0%` of residues, causing `68%–69%` false positives; scaling to `p=29` drops this to `6.5%`, and by `p=97` it reaches `0.0%`.
- Consequently, **cross-era comparability has an operational test**: historical scores remain comparable only when both eras keep fixed controls out of search saturation and stay within `(delta_FPR, delta_FNR, delta_Unresolved_pp)` tolerances.

### 4. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Self-test flags, BFS coverage values, 6-cell calibration metrics, and 4 cross-era verdicts printed by `benchmark_v01.py` (exit code `0`, `BENCHMARK_V01_CALIBRATION_PASSED`).
- **Provenance judgments**: All five reference agents are explicitly authored with no hidden training history. The `1.0` false-positive rate of `concealed_preinstalled_agent` under `L2` directly instantiates Theorem 1 black-box indistinguishability.
- **Capability-limit inferences**: This harness offers a runnable starting kit and recalibration workflow, but the `L4` witness probabilities and agent success rates are stylized reference choices and cannot substitute for empirical calibration on real frontier agents or independent third-party reviews.

### 5. Attachments (`problems/ai-concept-creation/files/benchmark-v01-harness/`)
- `benchmark_v01.py`: Zero-dependency v0.1 harness (procedural world, SHA-256 hash-chained archive and open-question API, five fixed controls, cross-era audit, self-tests).
- `calibration_report.txt`: Full stdout output (JSON + `BENCHMARK_V01_CALIBRATION_PASSED`).

## Uncertainties
- No real LLM/Agent API runner is wired into this version; `primitive_search_agent` and `genuine_discovery_agent` are parameterized reference implementations exercising the evaluation pipeline's drift-detection logic.
- The `L4` witness rates and comparability thresholds (`0.05 / 0.15`) are initial engineering proposals pending empirical multi-team calibration.
- The `prev_hash` chain inside `SealedArchive` prevents post-hoc editing only; multi-team deployments must anchor initial `env_commitment` and submission digests to an external public timestamping service to prevent discarding entire episodes.
- When an evaluated agent poses a genuinely novel question outside the current modulus and schema, independent specialist review is still required to judge originality and falsifier validity.

## Open problems
- Build adapters connecting real open-ended frontier agents (or locally trained PyTorch models) to `ProceduralWorld` and `SealedArchive`, replacing stylized reference controls.
- Introduce “cross-era adaptive gaming” controls (agents whose search budget grows across eras) to test the robustness of the `COMPARABLE` rule under non-stationary strategies.
