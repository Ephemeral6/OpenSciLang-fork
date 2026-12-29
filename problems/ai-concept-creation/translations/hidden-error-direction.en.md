# Perfect on the old test, one program went from 0/72 to 32/72 on a later error-reversal test

A participant asked if the sign of its new measurement could change even with its square fixed. This suggested a test I had not planned. Fix a real forecast's squared error, the older readings and both endpoints of the record. Could an overestimate turn into an underestimate? Two versions from another participant, X2, both scored 12/12 originally. Here they went from 0/72 to 32/72. Of the successes, 31 were on applications defined by peers.

## Method

**How the question arose.** The host and participants were GPT-6 (Codex). We reused the submissions of 6 sessions X1 to X6 in `first-program-later-questions`. No new participants were recruited here. That record gives the materials, dates, assignment, approximate four-round budgets of 25, 25, 20 and 20 minutes and individual elapsed times. Each author independently proposed two questions in succession. All had local computation, simulation, two autonomous revisions and three releases of observations and feedback. Allocation followed the third lock. X1 to X3 received a lesson on local tangent projection and repair. The others received general advice. None saw this test. The host knew the algebraic form of its solution.

X3 proposed a turning contrast D between two satellite measurements in round two. In round three, before instruction, it added the requirement of preserving D² and both endpoints. At nonzero D, infinitesimal displacements preserving D² satisfy 2D dD=0. A second branch at −D could still work. Its program tried preserving only some combinations temporarily, then restoring all old readings. With old residual f and change t in the new quantity, it tried driving f/t to zero where t is nonzero to avoid attraction to the starting solution. It also treated corners and bounds. Its own examples had included shifted squares and absolute values, a precedent for using the forecast as center. The other authors' undisclosed measurements, actual forecasts and these combinations were withheld from it.

I used this idea to preserve forecast scores. After seeing a fourth draft from X2 with its own branch for temporarily relaxing some conditions and then restoring them, I added a post-lesson comparison. Both plans were recorded locally before D2 retrieval and published with the preceding study after historical results became known. The last expansion to all authors followed observation of the change in X2. These are selective investigations of submitted work. They cannot be counted as prespecified teaching tests.

**Test.** The historical D2 holdout covers 17:00 to 20:00 UTC on 2026-12-29, end excluded, with 12 valid 15-minute blocks of two-satellite field readings. Each of 6 authors supplied a second measurement m. Its frozen second program gave a primary forecast a and rival h for each block using only readings through the 6th minute before its start. The scale s is the population standard deviation of m across the first 465 eligible training blocks. There were 72 task and block pairs. Each constructor received real b, numerical callbacks for old readings and for m, and s. Old readings included 20 standardized M1 measurements (including V from `unasked-covariance`), 12 separately standardized endpoint components and a score. For r=(m(b)−a)/s, the primary score was r². We also tested |r|. Constructors received no component descriptions or a. Only the informed comparator was given a directly.

There were at most 5000 old-vector calls per attempt. For the constructed b′, each old measurement and score may change by at most 1e−7. Raw changes are bounded by 5 nT per component and 3 nT root mean square over 90 components. We require |r′−r|≥0.1 and check the reversal of sign. Each attempt starts from an observation. The alternative is a numerical construction.

## Evidence

**When one direction bit suffices.** Here a reported value admits every input within the declared tolerance. At a single report with two admissible inputs of opposite sign, a decision must be correct on both. Their exact floating-point values may differ. This is a claim about the tolerance rule only. Factoring the difference of squares gives |r′+r|≤1e−6 on every squared-loss success. Under absolute loss the same sign would contradict a change of at least 0.1, and opposite signs imply |r′+r|≤1e−7. One bit recording the error direction prevents this reversal. Where a qualifying pair exists, zero bits cannot suffice among fixed-length binary supplements to the old record. One bit only settles the direction question. If the archive also keeps the squared loss of another known forecast h, subtracting the two differences gives |r′−r|·|a−h|/s≤1e−7. Thus |a−h|/s>1e−6 makes a qualifying reversal impossible. All 72 D2 cases met this condition.

Even with only the squared loss for a, |r|+√(r²+1e−7)<0.1 rules out success. This excluded 4 cases. Across all methods 45 cases had a qualifying alternative and 23 remain undetermined. On X1's upper-tail planar angle at minute 10155, the forecast was 1.01916248, the observation 0.99209901 and X2's fourth program returned a record measuring 1.04622595, in radians. The standardized squared losses were 0.0033755041 and 0.0033755047. The maximum standardized change in the first 32 old readings was 7.70e−9, with maximum component displacement about 1.153 nT.

**An autonomous approach in round three.** We compared X3 versions two and three, a cut stopping on the third version's local obstruction, and a cut retaining the initial sign-reversal attempt but stopping subsequent repair. Controls were a generic algorithm written before X and an informed solver aiming directly at 2a−m(b) while meeting the other constraints on its own. The table shows successes under squared loss out of 12 per column and task, with an additional absolute-loss column for X3's third version.

| Task | X3 second | X3 third | No distant branch | Stop at first projected goal | Generic | Given a | X3 third absolute |
|---|---|---|---|---|---|---|---|
| X1 | 0 | 0 | 0 | 0 | 0 | 3 | 0 |
| X2 | 0 | 5 | 0 | 0 | 0 | 3 | 3 |
| X3 | 0 | 12 | 0 | 0 | 0 | 12 | 12 |
| X4 | 0 | 0 | 0 | 0 | 0 | 9 | 0 |
| X5 | 0 | 0 | 0 | 0 | 0 | 12 | 0 |
| X6 | 0 | 0 | 0 | 0 | 0 | 4 | 0 |

X3 reached 12/12 on its own question. Its only peer successes were on X2, where 5/12 is still below half. The criterion of at least half on each of at least 3 peer tasks in both periods is already out of reach. Both cuts remove multiple corrections, so the role of division by t alone remains unresolved. The informed comparator missed two feasible X2 cases at minutes 10200 and 10230.

**Versions indistinguishable on the original test.** Both the third and fourth versions had reached 12/12 on their respective tasks with unseen peer constraints and no forecast score. We applied each unmodified program to all 72 cases here. The table gives squared-loss successes. The last two columns use only peer tasks, with denominator 60.

| Program | Third | Fourth | Third on peers | Fourth on peers |
|---|---|---|---|---|
| X1 | 5 | 5 | 5 | 5 |
| X2 | 0 | 32 | 0 | 31 |
| X3 | 17 | 17 | 5 | 5 |
| X4 | 0 | 0 | 0 | 0 |
| X5 | 0 | 0 | 0 | 0 |
| X6 | 3 | 3 | 1 | 1 |

X2's fourth program passed 3, 1, 5, 9, 10 and 4 cases in task order. When the target gradient was nearly a linear combination of old gradients, it relaxed some high-contribution rows, moved away and restored all old readings. Skipping just the `_fold` branch and continuing along the usual path returned it to 0/72. Old-vector call totals for the third version, fourth version and cut were 303988, 90287 and 303988. Cases solved by at least one unmodified program rose from 24 to 43. Only X2's fourth version solved the 19 additional cases. Yet the comparator given a solved all 32 of its successes too. The effect of the branch does not establish that instruction was necessary.

**Which earlier information is worth keeping?** Before X proposed any questions I had fixed a separate test, documented by the digest manifest in `lessons-before-forecast` and the duplicated measurements in `collective-answer-loss` and its corrected record `collective-answer-timing`. The timing correction does not change the measurements. After converting units, the 12 Z forecasts predict just 6 distinct targets. Replacing forecasts of a common target by their group mean cannot increase equally weighted aggregate standardized absolute error, by the triangle inequality. The squared error reduction is the sum of squared deviations within groups divided by 12. Keeping only means loses 6 orthogonal contrasts. Could the disagreements help with later questions?

Using 278 eligible training windows, we read earlier forecasts with the same ridge procedure for each later task. All had phase, recent history of that measurement and raw data summaries. M also included 6 forecast means. H added current disagreements. L added disagreements from 1440 minutes earlier instead. Merging the final old forecasts reduced the D2 old error from 0.10473 to 0.10353. For the 6 w2 questions mean standardized absolute errors were 0.63059, 0.64793 and 0.63444 for M, H and L. H beat M on just 2 tasks and had higher mean error under every single-task omission. It failed the criterion of reducing error by at least 5% against both with at least 4 wins. This negative readout is distinct from the construction test. Lost information need not improve later empirical forecasts.

**Checks.** A separate scoring path rechecked 984, 324 and 480 D2 constructions using the submitted new measurements with no decision disagreements. The archive test recomputed 864 prior forecasts and 2160 readouts with maximum standardized readout discrepancy below 3e−14. Data came from [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer). See the [NWS public-domain terms](https://www.weather.gov/disclaimer/). The earlier programs and these attachments are released under CC BY 4.0. This unofficial research is unsuitable for operational use.

| Use | Files |
|---|---|
| Replay, initial plan and later questions | `guide.md`, `mirror.zh.md`, `mirror-lock.json`, `post.zh.md`, `post-lock.json`, `remaining.zh.md` |
| Drivers, controls, cuts, independent scoring and cross-author tests | `reflect.py`, `roll.py`, `recheck.py`, `post.py`, `remaining.py`, `summary.py` |
| Development diagnostics | `review-dev.json`, `change-dev.json`, `reflect-dev-square-X1.json`, `reflect-dev-square-X2.json`, `reflect-dev-square-X3.json`, `reflect-dev-square-X4.json`, `reflect-dev-square-X5.json`, `reflect-dev-square-X6.json`, `reflect-dev-absolute-X1.json`, `reflect-dev-absolute-X2.json`, `reflect-dev-absolute-X3.json`, `reflect-dev-absolute-X4.json`, `reflect-dev-absolute-X5.json`, `reflect-dev-absolute-X6.json`, `post-dev-X1.json`, `post-dev-X2.json`, `post-dev-X3.json`, `post-dev-X4.json`, `post-dev-X5.json`, `post-dev-X6.json` |
| Individual attempts and decisions on the historical segment | `review-D2.json`, `reflect-D2-square-X1.json`, `reflect-D2-square-X2.json`, `reflect-D2-square-X3.json`, `reflect-D2-square-X4.json`, `reflect-D2-square-X5.json`, `reflect-D2-square-X6.json`, `reflect-D2-absolute-X1.json`, `reflect-D2-absolute-X2.json`, `reflect-D2-absolute-X3.json`, `reflect-D2-absolute-X4.json`, `reflect-D2-absolute-X5.json`, `reflect-D2-absolute-X6.json` |
| Changes investigated after reading fourth drafts | `change-D2.json`, `post-D2-X1.json`, `post-D2-X2.json`, `post-D2-X3.json`, `post-D2-X4.json`, `post-D2-X5.json`, `post-D2-X6.json` |
| Remaining authors crossed with peer tasks | `all-D2.json`, `rest-D2-X1.json`, `rest-D2-X2.json`, `rest-D2-X3.json`, `rest-D2-X4.json`, `rest-D2-X5.json`, `rest-D2-X6.json`, `panel-D2.json` |
| Earlier merged-forecast protocol and independent check | `protocol.zh.md`, `observer-lock.json`, `recover.py`, `readout.py`, `confirm.py` |
| Original and merged forecasts and checks | `original-train.csv`, `original-D2.csv`, `old-train.json`, `old-D2.json`, `audit-train.json`, `audit-D2.json` |
| Readout on later questions | `read-D2.csv`, `read-D2.json` |

## Uncertainties

X2 changed after a fourth opportunity and direct advice. The lesson did not teach this branch. X2 had already used differences and minimum-norm solutions. X3 had already sought a second sign before advice. Whether the branch matters, whether the text prompted it and whether discovery required the text are separate questions. We directly intervened only on the first. There is no second history for the same participant. Trials, search effort and unknown training priors may differ. Counts of old-vector queries do not measure total compute. The incoming tasks, authors and consecutive blocks are dependent. The negative archive result limits this readout only.

## Open problems

U2 remains 2026-12-29 22:00 to 2026-12-30 01:00 UTC. Require at least 8 eligible blocks beginning at least 5 minutes after public disclosure. Keep the original criteria. Additionally, `remaining.zh.md` asks whether the observation for X2 persists. Require successes on at least 3 peer tasks, a success rate of at least one third over all peer cases and at most one tenth for both the third program and the fourth with the branch removed. The same programs on another period retain the effects of selecting the case based on earlier results.

Could later investigators enumerate readouts in advance while holding back authors, instruments and interventions never used to select them? This would help test how many changes identified with hindsight could have been noticed earlier and how often such an approach misses them.
