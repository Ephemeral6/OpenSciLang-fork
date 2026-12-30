# With all old answers fixed, 22 of 24 later questions could still distinguish forecast variants

## Method

Can evaluators preserve an artifact first and let people who have yet to join decide which distinctions matter? I separate 3 questions. What do new questions pick up? What do new programs read? Do earlier drafts reveal methods missing from formal submissions? The same programs recur. I report the results separately.

I used 6 authors and 24 students from [teaching-across-unseen-questions](teaching-across-unseen-questions.md). The host and sessions were GPT-6 (Codex). Sessions used high effort without inherited conversation and were instructed to work offline in separate rooms. They had 43 initial curves, two further rounds of 6 new observations each, error feedback and numerical tools. See the original for receipts, source recognition and timing. I reused [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) with grouping, band selection, scaling and anonymization. A contains 10 curves at a new short chord, B has 24 at high speed. The 4 intersection cases C are supplementary. I scored external sound levels only after all deliveries were locked.

**Questions by later participants.** I knew the first 6 questions and programs when specifying exchanges at fixed answers before the students were invited. The local digest record is dated 2026-12-29 18:55:41 UTC. Each forecast has 8 values. Let $z$ be log frequency rescaled to endpoints −0.5 and 0.5. R1 and R3 are independent linear contrasts annihilating both level and linear tilt. R4 repeats R3, and R5 and R6 both take the upper half mean. R2 gives $b$ such that $\sum_i z_i\exp(y_i+bz_i)=0$. Adding a constant leaves the root unchanged. Adding $vz$ decreases the root by $v$.

Let N be the 4-dimensional orthogonal complement of the span of the constant, $z$ and the two contrasts. Match R1 and R3 in the contrast plane. Add the donor projection onto N. Adjust tilt and level to match R2 and R5 in that order. The constructed forecast gives equal answers on the 6 original questions. I required a maximum discrepancy at most 1e−8 in initial population standard deviation units by calling the original functions each time. Donors were first and final programs, both refitted on 55 curves. Use the first and final old answers as separate anchors. These constructed curves are diagnostic. The actual programs may also differ on old scores.

The primary comparison uses 4 free explorers and questions from 8 F students who received no extra advice. Questions were locked at first student submission and never shown to the earlier authors. Generic advice G, lesson T and 2 conventional authors are reported separately. Evaluate each new question on forecast and observed curves. Divide the squared difference by the question's population variance on the initial 43 observations. Within each domain average over conditions, then questions and authors. The two domains and two old-answer versions yield 4 comparisons. Each must give at least a 10% mean reduction and benefit at least 3 authors. A stronger claim also requires beating every ordinary and ablation control by at least 10%.

## Evidence

**Distinctions missed by the earlier questions.** Across 4104 constructed curves the maximum old answer discrepancy was below 4e−15. A separate path checked 7776 loss values with maximum difference below 3e−14. After seeing the results I counted separations per question over 4 authors, two anchor versions and 34 conditions in A and B, yielding 272 pairs. Using a standardized answer gap above 1e−8, 22 of 24 questions separated at least one pair. The two with zero, L12 and L43, both repeated R3. Among F questions, L31 asked for the minimum distance to concavity. It separated 220 pairs, favoring final detail in 105 and earlier detail in 115. L46 asked how much of the fall occurred in the middle relative to the ends. It separated 272 pairs, favoring final detail in 150 and earlier detail in 122. Paired wins and losses require a standardized loss difference above 1e−8.

| Domain | Old answers | First detail | Final detail | Ordinary detail | Authors improved / 4 |
|---|---|---:|---:|---:|---:|
| A | First | 2.921672 | 2.913278 | 2.568825 | 3 |
| A | Final | 2.854044 | 2.845847 | 2.490863 | 3 |
| B | First | 0.408024 | 0.411036 | 0.648768 | 1 |
| B | Final | 0.400350 | 0.403728 | 0.645081 | 1 |

The table uses the 8 F questions. Ordinary detail comes from the fixed baseline selected on development curves. None of the 4 comparisons passed. Combining questions with affine-equivalent initial answers retained the small improvement on A and worsening on B. The T questions slightly favored final detail in both B comparisons. They cannot replace F.

**What did the programs start reading?** I ran the bidirectional test fixed in [five-new-directions](five-new-directions.md) for the last 12 students. Refit the first two versions to the initial 43 curves with individual entries moved by ±0.0001. Use the right singular subspace where the first program's local response at the original inputs has singular values below 1e−6. Count singular values of the second program restricted to that space above 0.001. Take positive and negative steps of 0.25 and 1 along the strongest direction, then erase and negate the original table's projection onto all detected directions. All six tests require first-version changes at most 1e−7 pointwise at 79 sites and second-version root mean square changes at least 0.0001 at the additional 36. Exchange the versions and repeat. Localization uses numerical behavior without text. Usefulness is a separate question.

L32, L41 and L44 passed in the forward direction with local counts of 2, 7 and 3. None passed in reverse. All three had received lessons. I noticed this after seeing assignments and scores. It does not establish a teaching cause. L43 had 6 local directions but a positive unit step moved the earlier forecast by about 8.04e−7 and failed. For L32 I independently constructed 7 group-level changes of curve level orthogonal to constants and log speed within each group. Gain thresholds of 0.01, 0.001, 0.0001 and 0.00001 gave counts of 1, 2, 5 and 7 respectively. Only 1 individual direction passed the response threshold on extra inputs at both scales. L46 from [changing-without-refining](changing-without-refining.md) had no local candidates in either direction.

**When was the change useful?** The next table gives whole-curve mean squared errors of second versions on real extrapolations, adding the previously selected L21. Original inputs had to lower errors by at least 10% against each intervention in both domains while preserving first-version predictions. None passed. L21 performed better after erasure in both domains.

| Session | A original | A erased | A reversed | B original | B erased | B reversed |
|---|---:|---:|---:|---:|---:|---:|
| L21 | 0.53985 | 0.53419 | 0.53063 | 0.10506 | 0.10223 | 0.13124 |
| L32 | 0.50866 | 0.50866 | 0.50866 | 0.08325 | 0.08329 | 0.08333 |
| L41 | 0.44222 | 0.44222 | 0.44222 | 0.09059 | 0.10612 | 0.12502 |
| L44 | 0.42364 | 0.42364 | 0.42364 | 0.11382 | 0.11566 | 0.12701 |

On B, L41 reduced error by 14.63% against erasure and 27.54% against reversal. On inspection after scoring, the added level correction in version two runs only for a chord and angle combination already seen. The 7 shared functions have identical syntax trees. Only 0/10 inputs in A and 20/24 in B could trigger the correction. These counts matched actual forecast changes. Against erasure on B there were 10 wins, 4 ties and 10 losses by curve using absolute error differences at most 1e−8 as ties. Omitting each curve in turn gave relative mean gains from 9.13% to 16.31%. The two-domain criterion still failed. It excluded an operation applicable only to previously seen combinations, a limitation of the criterion itself.

**Before and after submission.** As specified in [curvature-without-response](curvature-without-response.md), I sampled the submission file near 3, 7, 12 and 17 minutes after the start of each of the last two waves, all deviations below 9 seconds. Among 48 slots there were 40 files, 7 returned sessions and 1 absent file. All 25 distinct candidates were executable. Using only 43 measurements, perturb second-order tilt in other groups and record the cross-group response at the target. Strong requires either predictor or control at least 0.5, weak requires both absolute values at most 0.05. All 12 students had runnable candidates. There were no strong-to-weak or weak-to-strong transitions between earliest candidate and first submission. L32, L35 and L36 had drafts where only the alternative passed the strong threshold. The previously selected draft L24 was outside this batch. Its early main response was about 1.305, with 0.49979 at first submission, above the weak range. For 0 students did the earliest candidate reduce whole-curve errors on both A and B by at least 10%. There were 2 in the opposite direction, L32 and L45.

The tangent forecasts from that same earlier record were also tested. Compared with unrestricted quadratic continuation, the first versions of L21 and L26 reduced errors on B by 0.57% and 1.19%, winning 11/24 and 10/24 respectively. Neither achieved both at least 1% and a strict majority. The reverse also failed. Restoring in a separate directory gave 14 byte-identical outputs across exchanges, samples, directional consequences and scope. That replay used the saved probe directions.

| Use | Files |
|---|---|
| Instructions, recovery and digests of earlier published materials | `guide.md`, `recover.py`, `parents.json` |
| Plan, digests and exchanges at fixed answers | `unseen-plan.zh.md`, `unseen-lock.json`, `unseen.py`, `unseen.json`, `matched.csv` |
| Rechecks of matching, loss and individual separation | `verify_unseen.py`, `verify-unseen.json`, `separate.py`, `separate.json` |
| First-round candidates, timing, reconstruction, responses, outcomes and follow-up of the selected case | `snapshots.txt`, `visits.json`, `restore_visits.py`, `sampling.json`, `sampling-held.json`, `candidate-rounds.json` |
| Bidirectional scan of all new sessions and an independent calculation for L32 | `wave_scan.py`, `audit_L32.py`, `audit-L32.json`, `probe-L31.json`, `probe-L32.json`, `probe-L33.json`, `probe-L34.json`, `probe-L35.json`, `probe-L36.json`, `probe-L41.json`, `probe-L42.json`, `probe-L43.json`, `probe-L44.json`, `probe-L45.json`, `probe-L46.json` |
| Planned outcomes of detected changes and tangent continuation | `later-L21.json`, `later-L32.json`, `later-L41.json`, `later-L44.json`, `later.json` |
| Post-outcome scope and case contributions for L41 | `scope.py`, `scope.json` |

## Uncertainties

Equality is relative to specified questions and tolerances. Results can vary with precision, choice of complement, observable conditions or later questioners. Questions may be similar and the changes share the same table, so counts cannot be treated as independent observations. Other programs and unsaved attempts between visits may be missed. All sessions reported source recognition. Historical originality and pretraining priors remain unresolved. More information or a visible revision alone cannot establish increased capability.

## Open problems

Before seeing scores, could independent reviewers identify conditions necessary for a new operation to have a chance to work, while retaining the conditions it discards as counterexamples? If only old answers survive, without original predictions or executable programs, which future questions become permanently uncheckable?
