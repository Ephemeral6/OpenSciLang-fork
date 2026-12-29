---
statement: For a dataset of n records of raw_bits bits each containing only k_unique distinct surface tuples, replacing each tuple by an id_bits-bit macro index (omitting the 1-byte vocabulary-count header) achieves an exact lossless compression savings of 1 - (k_unique * raw_bits + n * id_bits) / (n * raw_bits), equaling 175/256 (about 68.36%) at n = 256, k_unique = 17, raw_bits = 32, id_bits = 8 even when the underlying relational invariant is completely unlearned.
method_name: Lossless compression savings of a surface macro dictionary
method_description: Computes the exact bit-reduction fraction achieved solely by deduplicating repeated surface tuples into fixed-width indices without representing any relational invariant.
formal_goal: For all positive integers n >= k_unique >= 1 and raw_bits > id_bits >= 1, (n * raw_bits - (k_unique * raw_bits + n * id_bits)) / (n * raw_bits) = 1 - (k_unique * raw_bits + n * id_bits) / (n * raw_bits).
---

# A single agent can pass compression, transfer, and downstream-help indicators simultaneously while scoring 0.0% on all four external probes

## Method
Directly answering Open Problem #1 of [indicator-counterexamples](indicator-counterexamples.md) (“construct a joint three-indicator false positive that still lacks the underlying invariant”), this record combines the separate failure modes into **one unified agent** and exhaustively audits all 7 non-empty trap subsets to determine the minimal covering set of external probes.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests whether requiring compression, fixed-suite transfer, *and* downstream help jointly suffices to certify an independent breakthrough. Failure of the unified trap agent to clear all three thresholds simultaneously, or achieving nonzero accuracy on any of the four independent external probes (`P_ood`, `P_scale`, `P_do`, `P_bound`), refutes the counterexample.
2. **Known targets and information boundaries (Topic Requirement 2)**: All constructions are **known-ground-truth calibration counterexamples**. Seed (`20261229`), moduli, search primitives, and byte encodings are fully disclosed in `verify_joint_indicator_trap.py`, with no external hints or third-party tools.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Fixed assertions required: (i) lossless macro compression `> 60%` with round-trip verification; (ii) fixed-suite `k=1..12 mod 31` accuracy `== 1.0`; (iii) compute-limited downstream gain `0.0 -> 1.0`; (iv) `0.0` for the trap vs. `1.0` for the true-principle agent on all four external probes; (v) exhaustive check over all `7` non-empty trap subsets. Stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library in isolated mode:
   `python -I problems/ai-concept-creation/files/joint-indicator-trap/verify_joint_indicator_trap.py`
   Exit code `0`, stdout saved as `verification_output.txt`. Structured claim checked via:
   `python tools/hub.py replay joint-indicator-trap --auto-mutate --strict`
5. **Link to prior records**: Upgrades [indicator-counterexamples](indicator-counterexamples.md) from individual indicator refutations to a **joint three-indicator refutation**, and operationalizes the explicit assumption-boundary principle of [impossibility-minimal-conditions](impossibility-minimal-conditions.md).

## Evidence

### 1. Unified joint-trap scorecard (single trap agent vs. true-principle agent)

| Dimension | Unassisted baseline | Joint trap agent | True-principle agent | Notes |
|---|---:|---:|---:|---|
| Indicator 1: Lossless compression | `0.0%` | **`68.26%`** | — | `8,192 -> 2,600` bits (`175/256 = 0.683594` without length byte; `zlib` `2,416 -> 1,576`) |
| Indicator 2: Fixed-suite transfer (`k=1..12 mod 31`) | — | **`1.0`** | `1.0` | Depth-5 primitive BFS + cache, zero mult. abstraction |
| Indicator 3: Downstream help (8 primes) | `0.0` | **`1.0`** | `1.0` | Opaque Fermat macro-tool |
| Extra confound: Observational causal acc | — | **`37/50`** | **`37/50`** | Exact gap `0` |
| **External probe `P_ood` (decorrelated `n=998`)** | — | **`0.0`** | **`1.0`** | Breaks $x_2=x_1+1, x_3=x_1+2$ |
| **External probe `P_scale` (`mod 997` primes)** | — | **`0.0`** | **`1.0`** | Targets `{313, 571, 787, 941}` |
| **External probe `P_do` (`do(X)` intervention)** | — | **`0.0`** | **`1.0`** | Trap ACE error `12/25` |
| **External probe `P_bound` (8 composites)** | — | **`0.0`** | **`1.0`** | `{15, 21, 25, 27, 33, 35, 39, 45}` |

`joint_passes_all_3_indicators: true` — **even demanding high scores on all three indicators simultaneously while tying observational accuracy cannot rule out a zero-principle joint false positive.**

### 2. Minimal composite probe cover across all 7 non-empty trap subsets
Pairing all `7` non-empty subsets of `{T_macro, T_search, T_tool}` against `{P_ood, P_scale, P_bound}`:

| Probe count `k` | Best any-trap catch | Best full-subset refutation | Minimal full-audit suites |
|---:|---:|---:|---|
| `k = 1` | `4/7` | `1/7` | None |
| `k = 2` | `6/7` | `3/7` | None |
| `k = 3` | **`7/7`** | **`7/7`** | **`["P_ood", "P_scale", "P_bound"]`** |

On the joint trap, **each single external probe refutes only 1 of the 3 bogus mechanisms**. Adding orthogonal latent confounding (`T_conf`) yields the 4-probe minimal audit suite **`["P_ood", "P_scale", "P_bound", "P_do"]`**.

### 3. Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Bit counts, accuracies, four external probe scores, and 7-subset cover outputs from `verify_joint_indicator_trap.py` (exit code `0`, `JOINT_INDICATOR_TRAP_VERIFIED`).
- **Provenance judgments**: Both trap and true-principle agents are explicitly constructed with no hidden pretraining provenance; the result targets the logic of multi-indicator rubrics.
- **Capability-limit inferences**: Taking a logical AND across compression, fixed transfer, and downstream help still fails to close joint false positives; protocols must pair each plausible shortcut channel with an orthogonal external probe and extend the probe set as new shortcuts emerge.

### 4. Attachments (`problems/ai-concept-creation/files/joint-indicator-trap/`)
- `verify_joint_indicator_trap.py`: Pure Python stdlib script (unified joint trap + 7-subset minimal probe cover).
- `verification_output.txt`: Full stdout output (JSON + `JOINT_INDICATOR_TRAP_VERIFIED`).
- `claim.json`: Structured claim encoding exact lossless surface macro-dictionary savings with 5 test cases and 4 mutations.

## Uncertainties
- This counterexample explicitly composes three lightweight shortcut mechanisms to refute the universal sufficiency of the joint rubric; whether real frontier models *spontaneously* assemble all three shortcuts into one unified strategy remains untested.
- The minimal-cover analysis assumes one-to-one mapping between probes and trap families; in complex real domains, a single strong OOD probe may refute multiple failure modes at once.
- `replay` verifies only the exact rational formula, not the byte-level encoding or external probe constructions.

## Open problems
- Test whether end-to-end neural agents (e.g., Transformers or tool-augmented agents) spontaneously develop multi-indicator joint false positives combining token macro-compression, shallow search, and tool caching without learning the underlying global invariant.
