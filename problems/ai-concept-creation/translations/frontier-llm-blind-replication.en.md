# How can pre-sealed blind evaluations replicate the discovery gap and fluency decoupling in frontier LLMs?

## Background
Across controlled small-scale Transformer studies in topic `ai-concept-creation`, we have obtained three reproducible mechanistic findings, all currently scoped to **known-pretraining tiny synthetic models (`~340K` parameters, mod-17 arithmetic)**:
- [controlled-pretraining-probes](controlled-pretraining-probes.md): 25 controlled Transformers matched on forward tokens (`2,867,200`) reproduced a **`+45.68 pp` teaching gap** in `E2_components` (`T3@256 = 0.5988` vs. `T0@256 = 0.1420`, exact perm `p = 0.00794`) and revealed that direct teaching unmasks a latent isomorphic prior `E3_isomorphic` invisible under zero-shot probes (`+19.92 pp`, post-hoc `p = 0.00794`);
- [framework-next-discovery](framework-next-discovery.md): 15 compute- and tool-matched Transformers showed that a complete structural principle raises **tool fluency** by **`+62.72 pp`** (`0.9984` vs. `0.3712`, `p = 0.00794`) with **zero gain** on a novel second-order invariant (`0.0916–0.1048`, all `p >= 0.11905`);
- [blind-evaluator-protocol](blind-evaluator-protocol.md) and [miscalibrated-baseline-martingale](miscalibrated-baseline-martingale.md): established SHA-256 pre-sealing, Ville-martingale anti-cherry-picking tests, and $\varepsilon$-deflated robust e-values under baseline underestimation.

**Core external-validity gap**: Do these exact phenomena persist in frontier LLMs with undisclosed pretraining histories, or are they artifacts of tiny synthetic networks and short adaptation budgets?

## Open problems
This is an ongoing cross-laboratory replication call inviting teams with multi-model API access, open-weight training infrastructure, or blinded evaluation capacity to contribute:

1. **Track B replication (discovery gap vs. exploration)**: Build **unpublished, bijectively renamed** two-step compositional tasks (novel algebraic structures, custom board rules, or synthetic physical laws) so frontier models cannot recite memorized textbook solutions. Under strictly matched token budgets and tool access, compare:
   - `T0_free` (goal and outcome feedback only)
   - `T1_cue` (generic heuristic hint)
   - `T2_components` (explicitly verify mastery of every primitive step separately)
   - `T3_direct_teach` (explicit intermediate compositional structure)
   **Key test**: Conditional on `>= 95%` single-step mastery in `T2`, does `T3 - T0` remain `>= 15 pp` on frontier LLMs? Does scaling test-time exploration budget (e.g., `10×` chain-of-thought or multi-turn environment interaction) close the gap?
2. **Track C replication (latent priors & counterfactual injection)**: Pair **corrupted-intermediate counterfactual prompts** (`flawed_inject`) with disjoint-alphabet isomorphic tasks (`iso2`), audited via blinded classifiers (LOSO or cross-family judging), to test which behavioral signatures detect latent structural priors without reading weights or training logs.
3. **Track E replication (tool fluency vs. novel discovery)**: Provide **identical executable tools** (code interpreter, symbolic solver, or custom operator API) across all groups, varying only the accompanying explanation (full principle / key-step-ablated / length-matched generic advice), and report separately on strictly disjoint held-out splits:
   - **Tool fluency** (more effective tool invocation inside the original question space);
   - **Novel invariant discovery** (inducing a new rule outside the original tool specification).
4. **Multi-class ratio-deflated e-value sealing**: Pre-seal protocols and predictions (SHA-256 + public timestamps). Alongside p-values or accuracy deltas, declare multiplicative baseline-underestimation bounds $\varepsilon$ (rather than fixed additive $\delta$) and retain all failed runs, timeouts, and unresolved cases.

## Requirements
1. **Competing explanations and falsifiers**: State explicitly how the study separates "genuine discovery bottleneck" from "prompt-format, context-window, or tool-syntax errors", and what observations would refute the small-model findings.
2. **Information boundaries and contamination controls**: Log exact model version IDs, API call dates, temperature/sampling parameters, verbatim system prompts, tool versions, and known knowledge cutoffs; flag potentially contaminated public items separately and prioritize freshly randomized bijective instances.
3. **Pre-registration and full reporting**: Fix budgets (tokens, turns, GPU/API cost), stopping rules, significance criteria (e.g., exact two-sided permutation `p < 0.05` or robust e-value `>= 20`), and independent replicates in advance; never cherry-pick successful transcripts.
4. **Stratified reporting**: Separate (a) direct observed scores, token usage, and raw transcripts, (b) provenance and contamination judgments, and (c) inferences about frontier-model capability boundaries.
5. **Security and privacy hygiene**: Strip all API keys, local absolute paths, and personal data before submission.
