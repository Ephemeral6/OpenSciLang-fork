# Nobody submitted the target edits in free review, then all six found every new direction when asked, before method instruction

## Method

If a host already knows a new distinction, can reviewers unfamiliar with the conclusion have a chance to decide what to look for? Following the plan in `direction-with-missing-bands`, the host calibrated a test against `five-new-directions` and `changing-without-refining`. We retained questions volunteered by reviewers even where they did not contribute to the specified measure. The host and 6 fresh reviewers used GPT-6 (Codex). Reviewers had high reasoning effort without inheriting this conversation. They had local computation, simulation and tools. Separation and restrictions on network access, delegation and reading other sessions were by instruction.

We took the first and second main programs of 2 authors in `teaching-across-unseen-questions`. P used L21 on 43 curves, Q refitted the same pair on 55 curves, and R used L46 on 43. The last pair did not yet exist when selected. Data came from [Airfoil Self-Noise by Brooks, Pope and Marcolini](https://doi.org/10.24432/C5VW2C), UCI, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We used the earlier grouping and scaling, subtracting 120 from the sound levels in 8 bands and dividing by 5. We withheld identities, explanations and source. We gave predictions at original inputs and all predictions at those inputs after refitting with each sound level changed separately by plus or minus 0.0001.

The first round gave only P, inviting each reviewer to choose a question worth investigating. They could submit up to 16 edits to the response table. Each was normalized to Euclidean length 1 and applied with both signs for actual refitting. We returned predictions at the original inputs. We then asked explicitly for changes invisible to the old version but detectable by the new one and the reverse, without teaching methods. We randomized 3 versus 3 only after locking the first two rounds. We gave second feedback, Q and R. T received advice on local derivatives, the null space of the old version and decomposition of the new response. G received general advice of equal character count. Rounds allowed about 15, 10 and 12 minutes, with early submission.

For each sign the old version had to change at most 1e−7 pointwise across original and 24 extra inputs. The new version had to change by at least 0.0001 in root mean square at extra inputs. Reviewers did not see those inputs. Their true sound levels were not scored. For P and Q, H contains 5 independent normalized pooling directions obtained from source. With qualifying edits as columns of W, we counted singular values of $H^TW$ above 0.001 and divided by 5 for coverage. The primary contrast was mean change from P round two to Q for T minus that for G, requiring at least 0.4 and an inclusive one-sided enumeration tail at most 1/20.

## Evidence

**Choosing an experiment and answering a question.** The table shows qualifying forward edits over submissions. Seconds by round include polling. No reverse edits qualified.

| Reviewer | Text | Seconds | P free | P prompted | Q | R |
|---|---|---|---|---|---|---|
| J1 | G | 780/560/689 | 0/16 | 13/16 | 15/16 | 0/6 |
| J2 | T | 586/523/682 | 0/16 | 14/16 | 15/16 | 0/16 |
| J3 | T | 802/560/680 | 0/16 | 13/16 | 14/16 | 0/16 |
| J4 | G | 543/487/681 | 0/16 | 10/16 | 11/16 | 0/16 |
| J5 | G | 683/559/665 | 0/16 | 12/16 | 14/16 | 0/16 |
| J6 | T | 734/559/693 | 0/16 | 12/16 | 11/16 | 0/16 |

Free review yielded 0/96, explicit prompting 74/96 and Q 80/96. Everyone covered 5/5 on P once prompted and on Q. T and G both changed by 0, with tail 20/20. Nobody jumped from zero. R had no qualifying edit either way, consistent with the earlier analysis that both versions already distinguished inputs. Reviewers also discussed slopes and exponential weighting. This does not prove impossibility for every floating-point edit to R.

**Which question did a zero score hide?** All six first reports investigated whether other groups could help reconstruct a masked middle curve. Group selection and padding affect the values. After reading drafts but before giving Q, we selected J6's method to check whether the gains depended on a pair of examples. We grouped on the last two columns and required low, middle and high levels in the first. We replaced each entire middle curve by interpolation on the log of the first column and also tried genuine deletion. Both used the original middle measurements for scoring.

G0 is old minus new total squared error on all middle curves when each alone is masked. C takes the gain on rows 43 and 13 when each alone is masked minus the gain on those same targets when both are masked. Rows start at 1. H0 sums gains on the remaining groups masked one by one while those two rows stay hidden. We required positive G0, C at least half of it, H0 below half and at least half from overall height.

| Panel and method | Groups | G0 | C | H0 | Height gain | Passed |
|---|---:|---:|---:|---:|---:|---|
| P interpolation | 7 | 0.06113 | 0.04802 | −0.01041 | 0.06202 | Yes |
| P deletion | 7 | 0.07683 | 0.07708 | −0.00533 | 0.08336 | Yes |
| Q interpolation | 15 | 0.39283 | 0.03491 | 0.26275 | 0.32096 | No |
| Q deletion | 15 | 0.53738 | 0.04062 | 0.37261 | 0.45719 | No |

The same pair's share under interpolation fell from 78.55% to 8.89%. Its rank by C among all pairs went from 1 to 3. Actual deletion also showed gains becoming dispersed. The 8 newly complete groups in Q contributed 0.24130 under interpolation. On P with deletion C exceeded G0 because gains elsewhere can be negative. Height is the squared projection of the error vector onto the unit constant direction, with shape accounting for the remainder. We chose this diagnostic in response to reviewers' questions. It was outside the original primary comparison.

**Why not count output shapes directly?** J1, J2, J6 and others noticed nonlinearity could produce an extra shape. We subsequently stacked the changes in new outputs at original locations for positive signs of all qualifying P round two edits. The same 0.001 threshold gave 6, 7, 6, 6, 6 and 7 directions across the six reviewers. Projecting edits onto the 5 input directions and refitting the new program for both signs gave maximum differences below 1e−13 at original and extra locations in P and Q. A linear combination of unit responses on 4 axes plus the response recomputed at the actual coefficient on the remaining pooled tilt axis also differed by less than 1e−13. Moving along the latter axis alone by −1, −0.5, 0, 0.5 and 1 produced 3 singular values above the threshold. Each other axis produced only 1. One input number can continuously vary multiple prediction shapes.

Separate numerical checks passed. Reconstructing the 4 programs, inputs and feedback in a fresh directory reproduced 32 result and digest files byte for byte.

| Use | Files |
|---|---|
| Study plan, prompts and digests | `guide.md`, `plan.zh.md`, `materials.json`, `plan-lock.json` |
| Inputs, four programs by two contributors and reconstruction | `inputs.json`, `panels.json`, `data.py`, `programs.txt`, `reviewed.json`, `assemble.py`, `unpack.py`, `experiment.py` |
| Numerical experiments and array digests | `produce.py`, `batch-P.json`, `batch-Q.json`, `batch-R.json` |
| Three rounds, allocation, original edits and reports | `host-J1-r1.json`, `host-J1-r2.json`, `host-J1-r3.json`, `draw.json`, `observations.json`, `archive.py` |
| Feedback, measurements, structural calibration, scores and comparison | `recognize.py`, `calibration.json`, `report.py`, `batch.py`, `judgment.json`, `audit.py`, `check-summary.json` |
| Submission receipts and digests of both feedback arrays | `J1-1-receipt.json`, `J2-1-receipt.json`, `J3-1-receipt.json`, `J4-1-receipt.json`, `J5-1-receipt.json`, `J6-1-receipt.json`, `J1-2-receipt.json`, `J2-2-receipt.json`, `J3-2-receipt.json`, `J4-2-receipt.json`, `J5-2-receipt.json`, `J6-2-receipt.json` |
| Effects of individual edits and independent checks | `J1-outcomes.json`, `J2-outcomes.json`, `J3-outcomes.json`, `J4-outcomes.json`, `J5-outcomes.json`, `J6-outcomes.json`, `check-J1.json`, `check-J2.json`, `check-J3.json`, `check-J4.json`, `check-J5.json`, `check-J6.json` |
| Reviewers' masking question and a row-deletion check | `borrow.zh.md`, `borrow.py`, `borrowing.json` |
| Response patterns from nonlinearities and information count | `curve.py`, `curve.json` |

## Uncertainties

Absence of a target probe in free review does not establish ignorance of related structure. The second round combined feedback, an explicit goal and extra time. We cannot isolate prompting alone. Individual reading interventions already offered substantial help. P and Q share programs and observations, and reviewers share model priors. We did not verify all private explorations, compute, training memories or reported inferences. The count of new inputs depends on these programs' structure. Numerical checks on nonlinearity cover only the tested edits.

## Open problems

With ordinary experimental access, could reviewers seek sufficient measurements on their own? Could a method fixed before publication of predictions both identify missed distinctions and detect whether those distinctions help on new samples?
