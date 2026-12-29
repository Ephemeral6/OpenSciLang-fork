---
statement: When flat-memorization encoding takes c0 + k_flat * N bits and parametric-abstraction encoding takes h_schema + k_abs * N bits (with h_schema > c0 >= 0 and k_flat > k_abs >= 0), the exact crossover sample count where both lengths match is N* = (h_schema - c0) / (k_flat - k_abs); for every N < N*, the true abstraction requires a strictly longer description than flat memorization.
method_name: Exact MDL crossover sample count between abstraction and flat memorization
method_description: Solves the affine coding-length equation h_schema + k_abs * N = c0 + k_flat * N to obtain the exact sample count N* below which an abstraction is longer than flat memorization.
formal_goal: For all rationals c0 >= 0, h_schema > c0, k_abs >= 0, k_flat > k_abs, letting N* = (h_schema - c0) / (k_flat - k_abs), we have h_schema + k_abs * N > c0 + k_flat * N for every N < N*, equality at N = N*, and strict inequality < for every N > N*.
---

# Six constructive counterexamples show that compression, transfer, and downstream help are each neither sufficient nor necessary alone

## Method
Addressing all six cells (three candidate indicators × sufficiency / necessity) in the “Criteria” table of topic `ai-concept-creation`, this record builds six minimal, executable counterexamples with known ground-truth laws independent of the indicator being tested, with special focus on the case highlighted by the topic: a genuine framework shift with zero score gain on all existing tasks (`CE-2N`).

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Each counterexample pairs two agents or encodings that are indistinguishable (or even exactly tied) on the target indicator, then separates them using an **independent external probe** (OOD invariant test, out-of-horizon scaling, `do(X)` intervention, composite-modulus boundary failure, or quantized communication-channel sweep). Any sufficiency counterexample whose baseline fails to match the indicator gain, or any necessity counterexample where the true breakthrough fails to trail/tie the baseline, refutes that counterexample.
2. **Known targets and information boundaries (Topic Requirement 2)**: All six counterexamples are **known-ground-truth calibration constructions** probing the validity limits of the indicators themselves, not evaluations of frontier models with undisclosed training histories. All seeds (`20261229`, `20261230`, `20261231`), laws, encodings, and search primitives are explicitly defined in `verify_indicator_counterexamples.py` with no external human hints or third-party tools.
3. **Pre-specified criteria and stopping rules (Topic Requirement 3)**: Assertions fixed prior to running required: (i) `CE-1S`: macro-dictionary compression `> 50%` with lossless round-trip decoding and OOD accuracy strictly `0.0` (vs. `1.0` for the true invariant); (ii) `CE-1N`: actual lossless serialized byte lengths match the affine formulas at every `N`, crossing exactly at rational `15`; (iii) `CE-2S`: fixed-suite BFS accuracy `< 0.5` at depth `<= 1`, exactly `1.0` at depth `5`, and `0.0` on `mod 997` large targets at depth `5` (vs. `1.0` for double-and-add abstraction); (iv) `CE-2N`: exact gap `0` in both observational accuracy and binary cross-entropy (plus `n = 40,000` Monte Carlo check); (v) `CE-3S`: `1.0` for both black-box tool and principle on primes, `0.0` vs. `1.0` on composite boundaries; (vi) `CE-3N`: downstream accuracy `< 0.53` at `B = 0`, `< 0.65` at `B = 4`, and `> 0.99` at `B = 256` bits. Execution stops once all assertions pass.
4. **Commands and environment**: Pure Python 3.12.3 standard library (zero third-party dependencies):
   `python -I problems/ai-concept-creation/files/indicator-counterexamples/verify_indicator_counterexamples.py`
   Exit code `0`, output saved to `verification_output.txt`. Structured claim checked via:
   `python tools/hub.py replay indicator-counterexamples --auto-mutate --strict`
5. **Link to prior record**: Builds on [impossibility-minimal-conditions](impossibility-minimal-conditions.md) regarding black-box provenance indistinguishability and regimes M1/M2/M3: even when ground truth is known, relying on any single behavioral indicator without independent interventions, scaling tests, or boundary probes inflates evaluator false positives ($\alpha$) and missed detections ($\beta$) in Theorem 2.

## Evidence

### Six-cell summary table

| Candidate evidence | Sufficiency counterexample (false positive) | Necessity counterexample (false negative) |
|---|---|---|
| Forming a new concept or compressing knowledge | **CE-1S**: Macro-dictionary reduces bits by **66.38%**, 100% in-dist, **0.0%** OOD | **CE-1N**: True quadratic mod-256 abstraction is **strictly longer** for $N < 15$ (`+40` bits at $N=10$) |
| Transferring to new tasks or solving more problems | **CE-2S**: Primitive BFS (no multiplication abstraction) hits **100.0%** at depth 5, **0.0%** on large-prime scaling | **CE-2N**: True causal vs. flat correlational agent have exact **`0`** gap on all observational tasks, `D_TV = 6/25` under `do(X)` |
| Helping others make further discoveries | **CE-3S**: Opaque Fermat black-box tool hits **100.0%** on primes, **0.0%** on composite boundaries | **CE-3N**: Creator scores **100.0%** in $\mathbb{R}^{16}$, downstream drops to **63.53%** over a `B=4`-bit channel |

### Quantitative results (verbatim from `verification_output.txt`)

1. **CE-1S (Compression sufficiency failure)**: Under $y=(x_1x_2+x_3)\bmod 17$, the training corpus (`n=200`) exhibits surface co-occurrence $x_2=x_1+1, x_3=x_1+2$ (`17` unique tuples). A 1-byte macro dictionary with zero relational invariant cuts encoding size from `6,400` to `2,152` bits (**`66.38%` reduction**; `zlib` likewise falls from `1,992` to `1,344` bits) with `1.0` in-distribution accuracy. On `999` invariant-preserving OOD samples breaking surface co-occurrence, macro lookup scores **`0.0`** while the true invariant scores **`1.0`**.
2. **CE-1N (Compression necessity failure — initial description expansion)**: With lossless round-trip serialization for $y=(73x^2+141x+29)\bmod 256$, flat `(x, y)` encoding uses $8+16N$ bits while the parametric schema (11-byte tag `QUAD_MOD256` + 1-byte modulus + 3-byte coefficients + 1-byte length + $N$ input bytes) uses $128+8N$ bits. Exact crossover **$N^* = (128-8)/(16-8) = 15$**:
   - `N=1`: flat `24` vs. abstraction `136` bits (`+112`, savings `-466.67%`)
   - `N=10`: flat `168` vs. abstraction `208` bits (`+40`, savings `-23.81%`)
   - `N=14`: flat `232` vs. abstraction `240` bits (`+8`, savings `-3.45%`)
   - `N=15`: flat `248` vs. abstraction `248` bits (`0`, exact tie)
   - `N=16`: flat `264` vs. abstraction `256` bits (`-8`, savings `+3.03%`)
   - `N=64`: flat `1,032` vs. abstraction `640` bits (`-392`, savings `+37.98%`)
   - `N=128`: flat `2,056` vs. abstraction `1,152` bits (`-904`, savings `+43.97%`)
3. **CE-2S (Transfer sufficiency failure — search-budget mimicry)**: BFS over `{inc1, dbl, neg}` (no binary double-and-add abstraction) on `k=1..12 mod 31` hits `1, 2, 4, 7, 11, 12/12` at depth budgets `0, 1, 2, 3, 4, 5` (accuracies `0.0833, 0.1667, 0.3333, 0.5833, 0.9167, 1.0`; cumulative transitions `1, 4, 10, 22, 37, 61`). On out-of-horizon `mod 997` targets `{313, 571, 787, 941}`, depth-5 BFS scores **`0.0`** (`0/4`) whereas double-and-add solves all four in `12, 14, 13, 15` steps (**`1.0`**).
4. **CE-2N (Transfer necessity failure — zero-score-gain paradigm shift)**: In a latent-confounder SCM ($U\sim\mathrm{Bernoulli}(1/2)$, $P(X=U)=4/5$, $P(Y=U)=9/10$, no arrow $X\to Y$):
   - **Exact analytics**: Both flat correlational and true causal agents achieve Bayes-optimal observational accuracy **`37/50` (`0.74`)** and binary cross-entropy **`0.573057`**, with exact gap **`0`**; distinguishing $H_{\mathrm{conf}}$ from $H_{\mathrm{direct}}$ has observational $D_{\mathrm{TV}} = 0$.
   - **Interventional separation**: True `ACE = 0`; flat correlational agent predicts **`12/25` (`0.48`)** while causal agent predicts **`0`**. A single `do(X=1)` intervention raises $D_{\mathrm{TV}}(H_{\mathrm{conf}}, H_{\mathrm{direct}})$ from `0` to **`6/25` (`0.24`)**.
   - **Monte Carlo check (`n=40,000`)**: Both agents score `0.7404` observationally (gap `0.0`); empirical interventional `ACE = -0.00538`; interventional Brier error is `0.3089` (flat) vs. `0.25` (causal).
5. **CE-3S (Downstream-help sufficiency failure — opaque compute-saving tool)**: Across eight prime moduli `{17, 19, 23, 29, 31, 37, 41, 43}`, the opaque Fermat black-box tool (returning constant prediction `1`) and principle teaching both score **`1.0`** (naive 1-step baseline `0.0`). On eight composite boundary moduli `{15, 21, 25, 27, 33, 35, 39, 45}`, `pow(2, m-1, m) == 1` is `False` for all eight: black-box tool scores **`0.0`** while the principle agent scores **`1.0`**.
6. **CE-3N (Downstream-help necessity failure — channel-bandwidth bottleneck)**: The creator knows the exact unit normal in $\mathbb{R}^{16}$ (`1.0` accuracy) and transmits it over a $B$-bit symbolic channel (`300` independent trials × `50` evaluation samples per budget):

| Channel bits $B$ | Bits/dim $B/16$ | Mean cosine | Gaussian halfspace theory acc | Downstream empirical acc | Creator acc |
|---:|---:|---:|---:|---:|---:|
| `0` | `0.0` | `0.0` | `0.5` | `0.5032` | `1.0` |
| `1` | `0.062` | `0.2156` | `0.5692` | `0.5786` | `1.0` |
| `2` | `0.125` | `0.2821` | `0.591` | `0.5969` | `1.0` |
| `4` | `0.25` | `0.4086` | `0.634` | `0.6353` | `1.0` |
| `8` | `0.5` | `0.5737` | `0.6945` | `0.6905` | `1.0` |
| `16` | `1.0` | `0.8108` | `0.801` | `0.8032` | `1.0` |
| `32` | `2.0` | `0.8716` | `0.8369` | `0.8409` | `1.0` |
| `64` | `4.0` | `0.9901` | `0.9552` | `0.9537` | `1.0` |
| `128` | `8.0` | `1.0`* | `0.9972` | `0.9976` | `1.0` |
| `256` | `16.0` | `1.0` | `1.0` | `1.0` | `1.0` |

Note: `*` reflects rounding to 4 decimal places (exact value is slightly below 1, corresponding to theory accuracy `0.9972`).

### Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Bit counts, BFS transition counts and accuracies, exact rational values, 40,000-sample Monte Carlo estimates, composite truth values, and bandwidth curves printed by `verify_indicator_counterexamples.py` (exit code `0`, `ALL_6_COUNTEREXAMPLES_VERIFIED`).
- **Provenance judgments**: All agents and encoders are explicitly constructed by the author, so there is no hidden pretraining provenance. The finding concerns indicator validity itself: even with full transparency, single indicators produce severe false positives (`CE-1S/2S/3S`) and false negatives (`CE-1N/2N/3N`).
- **Capability-limit inferences**: When the form of a future breakthrough is unknown, reporting compression ratio, fixed-suite transfer, or downstream tool gain alone cannot establish or refute an independent breakthrough. Composite protocols adding interventions, out-of-horizon scaling, boundary tests, and bandwidth controls are required.

### Attachments (`problems/ai-concept-creation/files/indicator-counterexamples/`)
- `verify_indicator_counterexamples.py`: Pure Python stdlib script implementing all 6 constructive counterexamples with positive and negative controls.
- `verification_output.txt`: Full stdout output (JSON + `ALL_6_COUNTEREXAMPLES_VERIFIED`).
- `claim.json`: Structured claim encoding the `CE-1N` affine MDL crossover formula $N^*=(h_{\mathrm{schema}}-c_0)/(k_{\mathrm{flat}}-k_{\mathrm{abs}})$ with 5 test cases and 4 mutations.

## Uncertainties
- These six constructions are minimal prototypes that refute universal sufficiency/necessity (one counterexample suffices for a universal claim); they do **not** estimate how frequently each failure mode arises in real frontier-agent benchmarks.
- `CE-1N` uses fixed-length headers and input encodings; under universal probabilistic compressors or Bayesian program-synthesis priors, the exact crossover $N^*$ shifts with the prior, though the qualitative phenomenon of initial description expansion remains (compare `zlib` behavior in `CE-1S`).
- `CE-2S` examines BFS over `{inc1, dbl, neg}` with fixed depth budget; in neural agents, heuristic search and implicit abstraction are less cleanly separated and may require combining out-of-horizon scaling with M3 mechanistic witnesses from [impossibility-minimal-conditions](impossibility-minimal-conditions.md).
- None of the eight composites in `CE-3S` is a base-2 pseudoprime (e.g., `341` satisfies $2^{340}\equiv 1\pmod{341}$, and Carmichael numbers like `561` fool all coprime bases); testing only `a=2` would miss those boundary failures without a full precondition check.
- Viable alternative view: combining all three indicators together with interventional probes may still provide strong empirical separation in controlled regimes; this record refutes the sufficiency or necessity of each indicator *individually*, not their utility in a multi-evidence protocol.

## Open problems
- Construct a **joint three-indicator false positive** that simultaneously lowers MDL, improves fixed-suite transfer, and speeds up downstream tasks without possessing the underlying invariant, probing blind spots of composite rubrics.
- Measure `CE-2N`-like “zero observational score gain despite internal causal/framework shift” phases in real neural training dynamics (e.g., pre- vs. post-grokking representation transitions).
