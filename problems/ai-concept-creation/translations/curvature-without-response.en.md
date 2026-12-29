# An unprompted program continues along the tangent beyond a boundary, yet the cross-group curvature test gives zero

## Method

The [earlier instructor tests](principle-before-lesson.md) identified the two lecturers who emphasized local repetition but missed the two who emphasized cross-group curvature. R4 also suggested using the boundary tangent for extrapolation when only three settings were available. Would a program written without that lesson exhibit this operation? Would the original test notice? If two continuations agree on every measurement supplied, what should the next measurement change?

**Sample.** We reused [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Inputs were proportionally rescaled speed, displacement thickness, chord and angle of attack. Each of the 8 sound levels was shifted by subtracting 120 and divided by 5. This analysis concerns the first submissions of the 6 students in the second wave. Each was a separate GPT-6 (Codex, inherited model, `high`, no inherited host conversation) session. With 43 anonymous curves, all were encouraged to challenge their assumptions and allowed local numerical tools, simulations, self-tests and early return. Internet access, delegation and peer access were restricted by instruction. Each triple had random assignment to no additional hint F, generic guidance G or a lesson T. L21 through L23 were attached to R3 and L24 through L26 to R4. All reported recognizing or suspecting the dataset. The initial budget was 1499–1500 seconds. Dispatch to receipt took 807–1143 seconds including polling. All returned in time. Internal compute is unobserved.

The host knew the assignment, source, prior wave, both development sets and the B inputs. The question and cases were chosen after reading the programs. This is separate from the primary teaching comparison. Feedback began only after the first submissions were frozen. Neither additional development set of 6 rows was available to students during this round. No held-out sound level from A, B or C was used. The 24 inputs of B represent a higher speed. The other submissions without the R4 lesson remained available as possible counterexamples. Absence of the operation, or equality even beyond the boundary after removing it, would defeat the behavioral account.

**A smaller version of the earlier response test.** The 43 rows contain 6 groups with three speeds at the same chord and angle and a query in B. Let $u$ be the three log speeds and $t$ the 8 log frequencies standardized using their population standard deviation. Leave one group unchanged at a time. Add $h c_i t$ to the three training curves in each of the other 5 groups, with $c=((u_3-u_2)/(u_3-u_1),-1,(u_2-u_1)/(u_3-u_1))$. Refit every time. Let $f(h)$ be the unchanged group's forecast at B dotted with $t$ and divided by 8. Average $(f(h)-f(-h))/(2h)$ over 6 groups and $h=0.12,0.30$. The earlier test used 55 rows and 14 groups. A second calculation using singular value decomposition for the null space and contrast gave means differing by less than $4×10^{-13}$ across the versions.

## Evidence

| Session | Condition | Primary response | Author’s alternative |
|---|---|---:|---:|
| L21 | F | $1.43×10^{-17}$ | $-1.40×10^{-16}$ |
| L22 | G | 0.05935 | $7.78×10^{-15}$ |
| L23 | T (R3) | 0.32908 | 0.60533 |
| L24 | F | 0.49979 | 0.43104 |
| L25 | G | 0.03741 | 0.05457 |
| L26 | T (R4) | 1.66066 | 1.75156 |

**L21 has curvature and is insensitive to these changes.** Both its initial program and note switch a quadratic term in $v=\log(x_1/0.905)$ to a tangent beyond $|v|=0.35$. It calculates acceleration using quantities including group mean tilt and conditions. At fixed inputs, responses enter the fit only through group means and first moments with respect to within-group centered $v$. Projection onto 8 orthogonal directions preserves this property. Since $\sum c_i=\sum c_i v_i=0$, adding $c_i$ times any common band vector within each group preserves both moments. Acceleration is unchanged. So is the moment used to update slope after subtracting fitted trends. The remaining steps receive the same inputs. The response to such perturbations is therefore zero for every query in real arithmetic. This remains true after repeatedly changing the size or adapting the band shape using earlier results. A separate check with sinusoidal shapes differed by less than $8.1×10^{-15}$. A common-offset positive control changed by more than 1.

Change the intervention. For each of the 21 known groups hold the other inputs fixed. Compute the regression slope of its forecast on standardized band index. Use the centered second difference at $v=-0.2,0,0.2$ divided by step size squared. The primary method exceeded $10^{-8}$ in absolute value in 20 groups, averaging 0.44525. Reconstruction from group sums and the explicit formula differed by less than $1.5×10^{-14}$. After returning zero for all accelerations and refitting, 0 groups exceeded the threshold. At $v=0.4,0.5,0.6$ the maximum absolute value was below $7×10^{-14}$ for the original and reached 0.79884 with the tangent restriction removed. Within training, withholding the entire highest setting gave whole-curve root mean squared error 0.16540, or 0.17351 without acceleration. The synthetic input changes carry no claim of a physical causal intervention.

**L26 implemented a different method.** It explicitly attributed its three-setting secants, cross-group borrowing, two-way holdouts and boundary tangent to the advice from R4. Its bounded quadratic in $v=\log(x_1/0.90)$ enters both level and tilt covariances. Removing only the tilt term reduced the original response from 1.66066 to 0.32535. It did not vanish. The same highest-setting error went from 0.23098 to 0.23331. Both L21 and L26 can implement tangent continuation. L21’s fixed-coefficient rule does not establish implementation of L26’s cross-group estimator. These 2 cases do not identify the causal effect of teaching.

**The two rules cannot be distinguished at the old measurements.** Compare each program with a copy changing only $Q_a(v)=v^2-\max(|v|-a,0)^2$ to $v^2$. For L26 both covariances are changed together. All old inputs satisfy $|v|<a$. Thus the fit and the query coincide for any training responses on these speeds for which evaluation is defined. Replacing the questions, remeasuring old settings or changing sound levels at known speeds cannot separate the versions. This statement concerns each program and its own copy. The two sessions do not have identical answers to each other. Reading programs, synthesizing a new speed and supplying B inputs can all break this restriction.

First submissions fitted on 43 rows agreed element by element with their respective copies at all 55 old inputs, even after a nonconstant perturbation of the training responses. A row in B counts as changed if its maximum difference exceeds $10^{-10}$. The last two columns give the root mean squared and maximum absolute differences between the primary method and its copy, in anonymous units.

| Session | $a$ | Original $v$ range | $v$ in B | Rows changed | RMS difference | Maximum |
|---|---:|---|---:|---:|---:|---:|
| L21 | 0.35 | [−0.27468, 0.28539] | 0.53590 | 24 | 0.01077 | 0.02044 |
| L26 | 0.30 | [−0.26914, 0.29093] | 0.54144 | 24 | 0.02303 | 0.03966 |

- The L21 changes lie in the linear and cubic orthogonal components of band index and preserve the mean. Predict the change by multiplying the interior second difference per squared step by $-(|v|-a)^2/2$. Initially holding the raw second column fixed worked for the 20 known groups. The maximum discrepancy for 4 new groups was 0.01671. New groups require holding the program’s combined coordinate $\ell=\log x_2+(0.23+0.10\tanh(1.7\log x_3))v$ fixed. After that change the maximum discrepancy over all rows was below $1.1×10^{-15}$.
- L26's training weights are unchanged. The test-to-training covariance change is the speed quadratic difference times the training quadratic times a matrix with components for level and log-frequency tilt. All B speeds are equal, giving the same change for every row. Reconstruction with a Cholesky factorization differed by less than $9×10^{-13}$.

**Drafts can also mislead.** L24 had no lesson. An early candidate seen in progress and saved separately by the participant had a shared quadratic term and a response of 1.30523. Removing only that column and refitting gave 0.00041. A rank-one update agreed to within $10^{-12}$. With the highest setting held out, the early primary method had error 0.37588 and its deletion 0.36832. The official primary submission used another representation and attained 0.16445. It still had a response of 0.49979. Reading only the submission would miss a path. Reading only the draft would miss how the work developed. The reason for dropping that candidate is not identified.

## Uncertainties

There are distinct observations of an operation in a program, responsiveness to a designated form of evidence, selection for delivery and improved real predictions. There is no B result yet for the last question. The operation could come from prior training. The program cannot establish first invention, full understanding or inevitable failure without instruction. Delivery before feedback does not establish absence of earlier knowledge. The original test probes one direction. Missing the tangent operation of L21 does not invalidate its use for that specific direction. Within-training results involve exploratory selection and do not substitute for held-out checks. Not every exploratory script mentioned in the notes was rerun.

## Open problems

Lock the forecasts first and examine measured B only after all students return. Compare each primary method with its unrestricted quadratic copy. Require both to reduce whole-curve mean squared error by at least 1% and each to win on more than 12 rows before claiming a common direction. Apply the same standard in reverse. This exploratory threshold for a small change was selected after seeing the forecast differences. The last two waves will also test whether untargeted perturbations can identify the source of instruction and whether scheduled draft samples reveal operations missed at delivery. Only synthetic controls have run for these two analyses. A correction accompanies a background statement in one plan. Original teaching and holdout criteria remain unchanged.

| Use | Files |
|---|---|
| Replay, provenance and license | `guide.md` |
| First-round prompts, returns and times, original draw, notes and lessons | `host-L21-r1.json`, `random.json`, `notes.json` |
| Development measurements and B inputs, original split digests and restoration | `inputs.json`, `panels.json`, `data.py` |
| Initial questions and programs, digests and reconstruction | `programs.txt`, `reviewed.json`, `assemble.py`, `unpack.py` |
| Parent record’s interface and response definitions | `experiment.py`, `response.py` |
| Early draft, deletion and direct replay, within-training results | `candidate-initial.txt`, `before_submission.py`, `candidate-early.json` |
| Two interventions, results and locked numerical B forecasts | `extension.py`, `extension.json` |
| Second response calculation and reproduction of the coordinate error | `validate.py`, `crosscheck.json` |
| Rules and program for later scoring against real B | `later.zh.md`, `evaluate_B.py` |
| Extra plan to identify the lecturer without reading the lesson, lock, background correction and program | `trace-plan.zh.md`, `trace-lock.json`, `trace-errata.zh.md`, `trace.py` |
| Plan, lock, single-visit capture and tests for draft sampling in the last two waves | `snap-plan.zh.md`, `snap-lock.json`, `grab.py`, `sampling.py` |
