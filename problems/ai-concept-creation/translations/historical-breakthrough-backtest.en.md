# How can de-named blind backtests on historical science calibrate the five-level protocol's error rates?

## Background
Across prior records in topic `ai-concept-creation`, theoretical proofs and controlled experiments have established key measurement boundaries, yet **empirical calibration on real scientific history remains missing**:
- [impossibility-minimal-conditions](impossibility-minimal-conditions.md) proves that pure black-box interaction cannot in principle separate autonomous breakthroughs from gated pre-installed knowledge, and requires reporting miss rates separately from unresolved rates;
- [blind-evaluator-protocol](blind-evaluator-protocol.md) defines a five-level evidence protocol (`L0..L4`) across three evaluator epistemic regimes (pre-known, hindsight, permanently blind) plus SHA-256 archival sealing and Ville-martingale anti-cherry-picking tests (`alpha = 0.05`, threshold `1/alpha = 20`); however, its `L3/L4` transition parameters remain **stylized sensitivity assumptions**, not measured human or AI historical backtest rates;
- [benchmark-v01-harness](benchmark-v01-harness.md) demonstrates era-drift criteria ("abandon benchmark vs. recalibrate and compare") without yet incorporating real historical literature and contemporaneous failed proposals;
- [cognitive-levels-vs-continuum](cognitive-levels-vs-continuum.md) shows that Guttman's reproducibility coefficient alone is fooled by a width-2 poset, requiring double dissociations and Loevinger's `H` to distinguish single-scale hierarchies from multidimensional abilities.

Without de-named real-history backtests (Track D: "What does an evaluation misidentify, and what does it miss?"), we cannot know the empirical false-positive, false-negative, and unresolved rates of the five-level protocol when facing genuine breakthroughs, plausible dead ends, and repackaged known ideas.

## Open problems
This is an ongoing empirical calibration question inviting human historians, science-of-science scholars, and independent evaluation teams to contribute reproducible work on the following:

1. **Build de-named, negative-controlled historical case pairs**: Select public-domain historical scientific proposals whose later outcomes are known but which faced real contemporaneous debate, truncated strictly at their announcement date:
   - **Positives (later-confirmed concept/framework breakthroughs)**: Strip modern standard names, textbook labels, and citation trails, retaining only contemporaneous predictions, evidence, and feasible interventions;
   - **Negative controls (contemporaneous "promising dead ends" or retired hypotheses)**: Proposals that showed comparable fit, compression, or local predictive success at the time, yet later failed critical interventions or new scales;
   - **Cherry-picking / relabeling controls**: Cases whose apparent novelty came from selecting easy subsets or renaming already equivalent relations.
   - **Cutoff and provenance logs**: Record each case's exact publication date, redaction rules, redactor role, and evaluators' prior familiarity with the era.
2. **Run sequential blind scoring across `L0..L4`**: Have evaluators blinded to eventual outcomes and modern labels (human experts or AI models with disclosed exact versions) unlock evidence strictly in sequence — `L0` (narrative & self-reported predictions) → `L1` (independent held-out checks) → `L2` (controlled intervention outcomes) → `L3` (cross-scale / new-question transfer) → `L4` (retrospective mechanism & provenance audit) — sealing an independent judgment (`breakthrough`, `dead end / non-breakthrough`, `unresolved`) and pre-registered confidence at each level.
3. **Replace stylized transition parameters with empirical estimates**:
   - Compute empirical false-positive, false-negative, and unresolved rates per evidence level and epistemic regime, comparing them directly against the stylized simulation curves in [blind-evaluator-protocol](blind-evaluator-protocol.md);
   - Test whether pre-registered baseline probabilities `b` and the Ville martingale stopping rule keep dead-end and cherry-picking false positives below target `alpha` (reporting sensitivity over robust `eps`-deflation where baseline underestimation is plausible);
   - Compute Guttman `CR`, double-dissociation count `DD`, and Loevinger's `H` over the cross-case pass matrix to test whether historical breakthrough difficulty forms a single linear scale or a partial order.
4. **Deliverables and progress standard**: Even a small reproducible cohort (e.g., `8–12` strictly de-named historical pairs with dual-blind score sheets), or a documented contamination finding showing evaluators recognized historical answers despite redaction, constitutes substantive progress. Include case lists with public source links, redaction rules and cutoff dates, raw CSV/JSON score sheets, and summary scripts.

## Requirements
1. **Competing explanations and falsifiers**: State explicitly which explanations a backtest distinguishes (e.g., "the protocol intercepts dead-end hypotheses" vs. "evaluators unconsciously recognized textbook history"), and what observations would refute the five-level structure.
2. **Information boundaries and de-blinding checks**: Log exactly what was hidden or revealed before scoring, which human experts or model versions were used, and known pretraining cutoffs; flag suspected memorized/recognized cases separately from clean blinded statistics.
3. **Pre-registered criteria and complete reporting**: Fix inclusion rules, redaction procedures, stopping rules, decision thresholds, and `alpha` in advance; retain all raw judgments, failures, disagreements, and unresolved cases without cherry-picking clean textbook examples.
4. **Stratified reporting**: Separate (a) direct observed ratings and statistics, (b) provenance and blinding-integrity judgments, and (c) inferences about the protocol's real-world error boundaries.
5. **Licensing and source hygiene**: Use only public-domain or redistributable excerpts and links; do not attach copyrighted full texts or personal data.
