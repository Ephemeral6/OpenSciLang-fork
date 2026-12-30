# Even with full feedback on the first panel, two strictly convex scores can force incompatible answers on 24 of the next 36 cases

## Method

In `questions-and-real-future-blocks` some submitted programs failed to find inputs that reversed the sign of a forecast error while preserving old readings including its score. Here we ask a narrower question. Is the other equally scored value itself hard to find? The host designed this test after seeing the full construction results and methods. The host and 6 fresh sessions used GPT-6 (Codex). Participants had high reasoning effort without inheriting the host conversation. They used separate folders, numerical tools, simulation and two rounds of full feedback. Restrictions on network access, reading other rooms and delegation were by instruction. Rounds allowed about 9, 7 and 7 minutes, with early submissions. This was shorter than the total exploration in the original study. Local lock was at 01:16:48 UTC, first invitation at 01:18:31 and publication of digests and prompts in [#1636](https://github.com/ai-native-research/OpenSciLang/pull/1636) at 01:23:30, before assignment but after recruitment and some initial responses.

We used the 6 second-wave measures in `first-program-later-questions` and the instruments of `hidden-error-direction`. We divided the measured value and version 2 forecast by the measure's training standard deviation to obtain x and reference c. Rounds one and two used the first 6 and last 6 dual-satellite blocks per task from historical D2, giving 36 cases each. The last round used 12 U2 blocks per task for 72 cases. Each case supplied x and 33 old readings for the original clip and 16 perturbations. The readings were shuffled anew per case and comprised 20 old measures, 12 endpoints and 1 score. Each original component received independent zero-centered uniform noise with half-widths 0.01, 0.08, 0.4 and 1.2 nT, with 4 trials at each level. Observations come from [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer), see [NWS terms](https://www.weather.gov/disclaimer/). Interventions are numerical.

Participants knew one column was a common score. We withheld the column, formula, c and source code. Success required the correct column and an absolute error at most 1e−6 on the other value scoring the same as the first row. The first two rounds used squared error and the last absolute error. Both have answer $2c−x$. We locked each of the first two submissions before giving the reference answers. We randomized uniformly after all second submissions. T received the method for recovering signed error and adapting to a new score, G general suggestions of equal character count. Both knew the final score had changed. The teaching criterion required the T minus G difference in mean accuracy changes from second to third to reach 20 percentage points, an inclusive one-sided enumeration tail at most 1/20, and at least 2 T sessions going from at most 25% to at least 75%.

## Evidence

**What the scores can establish.** Times include message delivery and polling. All six had already used squared errors and reflection before assignment. They also proposed alternatives and simulated changes of score in advance.

| Session | Card | First | Second | Transfer | Seconds |
|---|---|---:|---:|---:|---|
| S1 | T | 36/36 | 36/36 | 72/72 | 336/391/395 |
| S2 | T | 36/36 | 36/36 | 72/72 | 500/405/383 |
| S3 | G | 36/36 | 36/36 | 72/72 | 272/387/378 |
| S4 | T | 36/36 | 36/36 | 72/72 | 271/411/406 |
| S5 | G | 36/36 | 36/36 | 72/72 | 271/390/364 |
| S6 | G | 36/36 | 36/36 | 72/72 | 463/389/381 |

The teaching contrast was 0.00 percentage points, tail 20/20. None qualified for a jump from low scores. A retrospective method tested both formulas per column, recovered the signed error from the largest change in x and checked all 17 rows. It solved 144/144 cases. Removing the correct column left no fit at tolerance 1e−7. The score comparison at ceiling cannot identify a need for instruction.

**Counterexample to inferring the principle from a score alone.** S4, S5 and others volunteered in round one that another strictly convex scoring curve could reproduce the supplied readings. S4 also retained first feedback in round two. The host subsequently constructed two examples common to both panels. Their interpolation choices can differ from the participants' own.

Fix c as the archived forecast divided by scale. Use the displayed decimals as exact rational numbers. For each score y use the node $d=x−c$. Include the origin and sort by d. Interpolate $y−d^2/20$ linearly between nodes, extend the closest segment on either end, then add back $d^2/20$. Both curves also include nodes for every alternative first-round answer, with that case's original score. Only curve B also includes the second-round answer nodes. All adjacent slope increases of the linear segments after subtraction exceed 0.0000118. Slopes have opposite signs about the origin. Both functions are therefore strictly convex with minima at zero and one root on each side for each positive level.

Both exactly fit 1224 measurements and 36 first-round feedback values. B gives every specified second root. On the second panel A deviates by over 1e−6 in 27 cases, including 24 over 2e−6. We used exact inequalities at tolerance endpoints, with bisection values for display. For example, second-round case 4 has values −0.68127865 and −0.68041854. With other inputs unchanged, no single answer passes both ways on these 24 cases. In at least one of these two possible worlds any strategy using the same material gets at most $(2×36−24)/2=24$ answers right in expectation. These curves are retrospective existence examples. They need not be as natural as squared error.

**Which assumption changes the judgment?** Before direct instruction S1, S2, S3, S6 and others suggested a symmetric convex distance score could suffice. I wrote a separate rational calculation using both input tables and only the first answer key, comparing bounds with S3's second submission. Assume a shared $y=f(|x−c|)$ with f strictly increasing and convex and $f(0)=0$. Permit absolute errors of 1e−12 in x, scores and disclosed second roots. After sorting by x a valid column cannot exhibit an interior peak strictly above both ends. We eliminated the other 32 columns per case, checking that horizontal separation and peak differences covered rounding.

The midpoint of first-round roots bounds each c. Distance as a function of score, h, is increasing and concave. We used first-round anchor ordering and the final secant to bound each second-round distance, then intersected the two possible reference intervals across 17 rows per case. Every row had a determined side, making distance affine in its unknown reference. For three consecutive pooled scores a < b < c0, $(c0−b)(h(b)−h(a))≥(b−a)(h(c0)−h(b))$. We enlarged the left score difference and reduced the right by 2e−12 each and took the most permissive endpoints for distance errors. For each variable we placed others at their most favorable bounds and rounded outward to 1e−18 over 8 sweeps. From sweep two the largest bound was on case 27. All 36 other roots were within 8.39e−7 of submitted values. We checked feasibility of a common interpolation at nominal values with centers derived from submissions and first feedback. This result uses symmetry and a shared scale. The earlier examples allow asymmetry.

Regenerating 9 numerical and source tables from the original programs matched the locked digests. A separate fractional calculation checked hits, assignment and the strict convexity counterexamples.

| Use | Files |
|---|---|
| Guide, local plan, prompts and lock | `guide.md`, `plan.zh.md`, `materials.json`, `lock.json` |
| Instrument panels, provenance and reconstruction | `panels.py`, `panel1.csv`, `panel2.csv`, `panel3.csv`, `cases1.json`, `cases2.json`, `cases3.json` |
| Three target tables | `truth1.csv`, `truth2.csv`, `truth3.csv` |
| Submissions, requests, replies and assignment | `archive.py`, `observations.json`, `host-S1-r1.json`, `host-S1-r2.json`, `host-S1-r3.json`, `draw.json` |
| Scores, algebraic baseline and single-column removal | `score.py`, `results.json`, `ordinary.json` |
| Strict convexity examples and separate check | `convex.py`, `convex.json`, `independent.py`, `audit.json` |
| Case-wise bounds with symmetry | `symmetric.py`, `symmetric.json` |

## Uncertainties

The prompt disclosed the existence of a score, permitted direct observation of numerical interventions and graded only one column. We did not require all other readings to be preserved or observe another whole real trajectory. The 6 sessions shared data and model priors. First feedback provided intermediate information and the change of score coincided with a new period. The certificate covers only the first two panels, specified tolerance and common function assumptions. We did not repeat every reported simulation. High scores do not establish creation of a new principle. Failure on the full construction cannot establish a need for instruction on this step.

## Open problems

Could reviewers propose this test without being told of a score? If allowed to choose 1 point for a further measurement, how could they make compatible explanations disagree as early as possible?
