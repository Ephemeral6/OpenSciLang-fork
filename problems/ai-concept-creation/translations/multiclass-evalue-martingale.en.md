# Multi-class e-value martingales show additive error amplifies FPR with K; ratio deflation restores control

## Method
Addressing Uncertainty #3 of [blind-evaluator-protocol](blind-evaluator-protocol.md) and extending [miscalibrated-baseline-martingale](miscalibrated-baseline-martingale.md), we generalize anytime-valid Ville martingales from binary Bernoulli ($K=2$) to **general $K$-class proper-scoring (likelihood-ratio) e-values**, covering the exact modular-arithmetic class counts $K\in\{2, 4, 17, 59\}$ used in our controlled Transformer studies.

1. **Competing explanations and falsifiers (topic requirement 1)**: Two competing intuitions about high-dimensional baseline calibration — (a) *Harmless smoothing*: a fixed `0.05` additive baseline underestimation $\delta$ gets diluted across large $K$ and does not threaten false-positive control; (b) *Ratio amplification*: the likelihood-ratio e-value $E(y)=q_y/\hat{b}_y$ admits a dimension-free multiplicative deflation bound $E_{\mathrm{rob}}=E(y)/(1+\varepsilon)$ whenever $b^*_k/\hat{b}_k \le 1+\varepsilon$, whereas fixed **additive** underestimation $\delta$ induces a $1+K\delta$ ratio blowup that breaks naive FPR control $\alpha=0.05$ as $K$ grows, while genuine-skill log-wealth drift obeys $D_{\mathrm{KL}}(q^*\|b^*)-\log(1+\varepsilon)$.
2. **Known targets and information boundaries (topic requirement 2)**: Exact rational arithmetic (`fractions.Fraction`) plus known-parameter vectorized Monte Carlo calibration with no external corpora or undisclosed pretraining history. Seed fixed at `20261229`; all parameters are explicit in `multiclass_evalue_martingale.py`.
3. **Pre-registered design and command (topic requirement 3)**:
   - *Exact rational checks*: across $K\in\{2,4,17,59\}$, uniform & skewed baselines, three prediction simplexes, and three multiplicative distortions $\varepsilon\in\{1/20,3/20,3/10\}$ (`60` checks).
   - *Main Monte Carlo grid*: `4,000` independent runs × `40` steps, `alpha=0.05` (threshold `20.0`), over $K\in\{2,4,17,59\}$ × $\varepsilon\in\{0,0.05,0.15,0.30\}$ × 4 regimes: `calibrated_null` ($q_0=0.65$), `cherrypick_null` (high-sharpness fixed guess $q_0=\min(0.95,\max(0.35,3/K))$ under uniform null — note: tests sharpness only, **not** multi-candidate adaptive selection), `adversarial_underest` (Kelly-optimal adversary matching $b^*_0=(1+\varepsilon)/K$), and `genuine_skill` ($q^*=p^*$ with $p_0=\max(0.50,\min(0.90,4/K))$).
   - *KL-wall sweep*: $K=17, p_0=0.25$ ($D_{\mathrm{KL}}=0.1914$, theoretical wall $\varepsilon^*=\exp(0.1914)-1=0.2110$), sweeping $\varepsilon\in[0,1.50]$.
   - *Additive-error blowup sweep*: fixed $\delta=0.05$ across $K\in\{2,4,17,59\}$, comparing induced ratio $1+K\delta$, naive LR e-value FPR, and ratio-deflated robust FPR.
   Command: `python -u multiclass_evalue_martingale.py` (NumPy `2.5.5` CPU, `0.69 s`, exit code `0`).

## Evidence

### 1. Exact rational verification (`60/60` passed)
- Across all uniform and skewed baselines for `K in {2,4,17,59}`, `max_exact_null_expectation = 1`;
- Across all multiplicative distortions $b^*_k/\hat{b}_k \le 1+\varepsilon$, ratio-deflated $E_{\mathrm{rob}}=(q_y/\hat{b}_y)/(1+\varepsilon)$ satisfies `max_robust_null_expectation = 1` (while naive point-mass attack hits exactly $1+\varepsilon$).

### 2. Fixed additive error $\delta = 0.05$ blowup with $K$ (`4,000` runs × `40` steps, $\alpha=0.05$)

| Classes $K$ | Additive error $\delta$ | Induced ratio $1+K\delta$ | $D_{\mathrm{KL}}(b^*\|\hat{b})$ | Naive LR e-value FPR | Ratio-deflated robust FPR |
|---:|---:|---:|---:|---:|---:|
| `2` | `0.05` | `1.10` | `0.0050` | `0.0000` | **`0.0000`** |
| `4` | `0.05` | `1.20` | `0.0064` | `0.0000` | **`0.0000`** |
| `17` | `0.05` | **`1.85`** | `0.0183` | **`0.0810`** (> $\alpha$) | **`0.0000`** |
| `59` | `0.05` | **`3.95`** | `0.0433` | **`0.3240`** (6.5× $\alpha$) | **`0.0000`** |

### 3. Main 16-condition grid (`4,000` runs × `40` steps, $\alpha=0.05$)

| $K$ | $\varepsilon$ | `cal_null` naive/robust | `sharp_null` naive/robust | `adv_under` naive/robust | `genuine_skill` naive/robust | Naive acc `cal_null` |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `0.00` | `0.0177 / 0.0177` | `0.0393 / 0.0393` | `0.0000 / 0.0000` | `0.9978 / 0.9978` | `0.3085` |
| `2` | `0.05` | `0.0168 / 0.0015` | `0.0380 / 0.0217` | `0.0000 / 0.0000` | `0.9988 / 0.9952` | `0.2903` |
| `2` | `0.15` | `0.0182 / 0.0000` | `0.0375 / 0.0190` | `0.0040 / 0.0000` | `0.9988 / 0.9620` | `0.2913` |
| `2` | `0.30` | `0.0143 / 0.0000` | `0.0403 / 0.0035` | **`0.3680 / 0.0000`** | `0.9980 / 0.7875` | `0.2988` |
| `4` | `0.00` | `0.0385 / 0.0385` | `0.0425 / 0.0425` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.2963` |
| `4` | `0.05` | `0.0333 / 0.0203` | `0.0345 / 0.0288` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.2913` |
| `4` | `0.15` | `0.0403 / 0.0143` | `0.0343 / 0.0097` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.2885` |
| `4` | `0.30` | `0.0312 / 0.0030` | `0.0350 / 0.0045` | `0.0262 / 0.0000` | `1.0000 / 0.9998` | `0.2958` |
| `17` | `0.00` | `0.0145 / 0.0145` | `0.0305 / 0.0305` | `0.0000 / 0.0000` | `0.9992 / 0.9992` | `0.0540` |
| `17` | `0.05` | `0.0152 / 0.0138` | `0.0238 / 0.0170` | `0.0000 / 0.0000` | `0.9990 / 0.9988` | `0.0520` |
| `17` | `0.15` | `0.0145 / 0.0138` | `0.0253 / 0.0073` | `0.0000 / 0.0000` | `0.9998 / 0.9990` | `0.0520` |
| `17` | `0.30` | `0.0132 / 0.0103` | `0.0272 / 0.0053` | `0.0000 / 0.0000` | `1.0000 / 0.9908` | `0.0540` |
| `59` | `0.00` | `0.0192 / 0.0192` | `0.0255 / 0.0255` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.0147` |
| `59` | `0.05` | `0.0243 / 0.0225` | `0.0262 / 0.0075` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.0180` |
| `59` | `0.15` | `0.0245 / 0.0227` | `0.0255 / 0.0055` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.0168` |
| `59` | `0.30` | `0.0213 / 0.0182` | `0.0270 / 0.0050` | `0.0000 / 0.0000` | `1.0000 / 1.0000` | `0.0135` |

### 4. $K=17$ mild-skill detection-wall sweep ($p_0=0.25, D_{\mathrm{KL}}=0.1914$, theoretical wall $\varepsilon^*=0.2110$)

| Multiplicative bound $\varepsilon$ | `0.00` | `0.20` | `0.50` | `0.80` | `1.00` | `1.50` |
|---|---:|---:|---:|---:|---:|---:|
| Expected log-drift $D_{\mathrm{KL}}-\log(1+\varepsilon)$ | `+0.1914` | `+0.0091` | `-0.2140` | `-0.3964` | `-0.5017` | `-0.7249` |
| 40-step detection power | **`0.9042`** | **`0.4900`** | `0.0895` | `0.0152` | `0.0090` | `0.0008` |

### 5. Stratified reporting of conclusions (topic requirement 4)
- **Direct observations**: All 60 exact rational checks satisfy null expectation `<= 1`; across all 16 calibrated/sharp-null grid entries, both naive and robust e-values stay `<= 0.0425 < 0.05` (far below naive accuracy stopping at `0.288–0.309` for $K=2,4$). Under fixed additive error $\delta=0.05$, naive LR e-value FPR climbs from `0.000` ($K=2,4$) to **`0.081` ($K=17$)** and **`0.324` ($K=59$)**, while ratio-deflated robust FPR stays at **`0.000`** everywhere. The $K=17$ power curve drops sharply past the theoretical wall $\varepsilon^*=0.2110$.
- **Provenance judgments**: All exact bounds and simulations are explicitly constructed with no undisclosed pretraining history.
- **Capability-limit inferences**: Supports hypothesis (b) — when extending Ville martingales to multi-class or LLM vocabulary-level log-score evaluation, **evaluators must specify multiplicative ratio error bounds (not fixed additive $\delta$)**, otherwise modest additive underestimation multiplies by $1+K\delta$ and breaks FPR control; minimum detectable skill $D_{\mathrm{KL}}(q^*\|b^*) > \log(1+\varepsilon)$ must be reported alongside.

### 6. Attachments (`problems/ai-concept-creation/files/multiclass-evalue-martingale/`)
- `multiclass_evalue_martingale.py`: Exact `Fraction` checker and vectorized multi-class Monte Carlo script.
- `verification_output.txt`: Complete UTF-8 JSON summary and completion marker (`elapsed_s = 0.69`, exit code `0`).

## Uncertainties
- **Unbounded continuous support not tested**: Only finite discrete $K$-class simplexes (up to $K=59$) were checked; unbounded continuous density ratios require additional truncation or ratio-boundedness assumptions.
- **`cherrypick_null` tests sharpness, not adaptive selection**: As noted in Method, the `cherrypick_null` grid entry only raises fixed prediction sharpness rather than simulating selection from multiple candidate queries (covered separately in [blind-evaluator-protocol](blind-evaluator-protocol.md)).
- **Single-class additive attack**: Spreading the additive deviation across multiple classes yields lower KL drift than the single-class worst case $1+K\delta$, though the worst-case bound still holds.

## Open problems
- Measure empirical maximum **multiplicative ratio underestimation** $1+\varepsilon$ of baseline language models on rare tokens ($K \sim 10^4\text{–}10^5$) and test truncated/mixture betting strategies (e.g., GRAPA) to preserve non-trivial power.
