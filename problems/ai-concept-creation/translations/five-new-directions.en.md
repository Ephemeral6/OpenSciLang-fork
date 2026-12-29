# Finding five new distinctions in two predictors by one session without naming a principle for the detector

## Method

An operational question is whether a later program can distinguish two data tables that the earlier program cannot tell apart. Does it also lose distinctions? Fix the input conditions and let $y$ denote a replaceable table of observations. Each program fits from scratch and predicts all original sites, giving $F(y)$ or $G(y)$. If every pair satisfies

$$G(y)=G(z)\ \Longrightarrow\ F(y)=F(z),$$

and the reverse has exceptions, this is a strict order of distinguishability. Given a new output, running the earlier program on any of its preimages gives the same result. Thus the old output can in principle be recovered from the new one. A counterexample precludes recovery in the opposite direction. This comparison is related to information ordering of statistical experiments, see [Buscemi, slide 6](https://www.math.cm.is.nagoya-u.ac.jp/~buscemi/slides/buscemi_aqis2016_tutorial.pdf#page=6). We use only the deterministic argument above. Future questions need not be enumerated. A finer partition does not itself establish higher cognition.

**Materials and timing.** In the [previous record](curvature-without-response.md) the no-hint session L21 reported a likely dataset match, independently used tangent continuation at the boundary and stated its assumption beyond three settings. The first submission was insensitive to a particular cross-group perturbation. This was an independent GPT-6 (Codex, inherited model, `high`, no inherited host conversation) session. It was encouraged to seek a breakthrough, with local Python, numerical trials and simulations. Room instructions restricted peer access, the Internet and delegation. It saw 43 anonymous curves. Only after the first submission was sealed did it receive 6 measurements and aggregate errors for its two methods and an ordinary baseline. No lesson, cross-group test or peer question was supplied. The two rounds allowed 1500 and 1200 seconds. Dispatch to receipt including polling took 1027 and 718 seconds. Early return was permitted. The host also used GPT-6. The source was [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Each of the 8 sound levels per curve was reduced by 120 and divided by 5. Pretraining, internal compute and undelivered attempts remain unknown.

**Selection.** The first main program’s mean squared error on the first feedback was 0.068299, above its alternative’s 0.068084. The second submission turned to estimating how rates of change vary across groups. The host selected the case after inspecting both programs, knew the second feedback, prior diagnostics and B inputs, and piloted numerical derivatives. The additional tests and plan for the last two waves were fixed after seeing direction counts but before making finite changes along them. The host was not blind throughout. We distinguish numerical localization, source-aware proof and measured consequences. No held-out sound levels from A, B or C have been used.

**Localization without descriptions.** Refit both programs on the same 43 rows. The localization step receives only $y$ and numerical interfaces. Perturb each of the 344 training readings by plus and minus 0.0001, refit and query all 43 original sites, with 688 fits per version. Call the approximate Jacobians $J,K$. Let the columns of $N$ be the right singular vectors of $J$ with singular values below 0.000001. Take the right singular vectors of $KN$ with singular values above 0.001. Map them back through $N$ to form the orthonormal columns of $D$. Swap versions to test for losses. The detector receives no speed, groups, formula or future scores. A flat spot can produce a zero derivative without invariance.

**Finite challenges.** Add and subtract $0.25d$ and $d$ for the leading direction $d$. Also erase or reverse the corresponding data component, giving $y-DD^\top y$ and $y-2DD^\top y$. Only after fixing the directions query the 12 additional development inputs and 24 B inputs. Every change must keep the earlier program’s maximum absolute deviation from itself over all 79 sites at most 0.0000001 and change the later program’s output over the additional 36 sites by a root mean square of at least 0.0001. The interventions alter training readings artificially. They are not wind tunnel measurements. Synthetic controls for changes only at original sites, a plateau, equal ranks with gains and losses, no gain, full rank and an actual gain all behaved as expected.

## Evidence

**Numerical result.** Among 56 locally insensitive directions of the first program, the second read 5. The singular values were 0.82314, 0.79424, 0.56199, 0.42684 and 0.29123. The largest remaining value was below $8×10^{-11}$. Reversing roles found no loss among 51 directions. Moving the invisibility threshold to 0.0000001 or 0.00001 left counts unchanged. With the second alternative retaining other revisions but dropping pooling, both directions of comparison gave 0 gains. All 6 finite challenges passed. The first program’s maximum difference was below $1.7×10^{-11}$ and the second’s minimum RMS difference at additional sites was 0.06762.

**Why exactly 5.** This is a separate argument using the source. Compare full outputs at the 43 sites in real arithmetic at the given conditions. The programs transform each curve into 8 orthogonal polynomial coordinates. Columns 3 and 4 define 21 groups. There are 6 groups with 1 setting, 8 with 2 settings and 7 with 3 settings. Let $v=\log(x_1/0.905)$. All settings lie within the quadratic segment. On each group and coordinate the predictions have the form

$$\hat m_i=\bar m+(v_i-\bar v)s+\tfrac12(v_i^2-\overline{v^2})a.$$

1. The first program uses only group means and within-group first centered moments against $v$. Means and inputs determine acceleration. Conversely, averaging recovers the means. Subtract the known quadratic part and recover slopes in repeated groups. Within each coordinate the slope correction is $K_s(VK_s+\lambda I)^{-1}b$. Here $V$ is diagonal with within-group log-speed variances, $b$ consists of the first moments minus known terms and $\lambda>0$. A singleton has zero variance and zero $b$ entry, so remove its equation and unknown. $K_s$ is a sum of positive semidefinite constant and Gaussian radial kernels and a strictly positive same-group diagonal. It is invertible. Writing the correction as $(V+\lambda K_s^{-1})^{-1}b$ gives recovery of $b$. Thus two tables agree under the first program exactly when these $8(21+15)=288$ numbers agree. Each remaining direction among $7×8=56$ is orthogonal to constants and $v$ within one triple in a suitable basis.
2. For each triple, the second program residualizes $v^2/2$ against the constant and linear terms, then regresses each coordinate on this residual. It pools the quadratic coefficients of the linear and cubic band coordinates across the 7 groups and those of the level coordinate within the program’s 3 zones. The zones contain 2, 4 and 1 groups. Denominators equal the respective group counts plus 3. These 5 linear quantities are independent, all inside the previous 56 directions. Other steps use only the old means and first moments in addition.
3. Invert the new outputs by recovering accelerations directly in the triples. Level acceleration is $g h_j+(1-g)h_2$, with gate $g$ determined by conditions and $j$ equal to 0 or 1 according to whether the angle is positive. Gates differ within a category and both categories occur. The three terms can be recovered, with smallest matrix singular value 0.99991. For the cubic band coordinate subtract a known term. The linear coordinate’s acceleration as a function of the desired pooled quantity $p$ is $p+w A(c-rp)$, with $w,r\ge0$, known $c$ and a nonincreasing clipped affine function $A$. It is strictly increasing. With all five terms recovered, accelerations and initial slopes are known in all groups. The same invertible relation as before recovers the earlier first moments.

Thus equality in the new program implies equality in the old. Changing the data along any one added direction gives a counterexample to the converse. This applies to real observation tables for which the programs are defined, without extrapolating from the few perturbations to all inputs. It depends on complete predictions and refitting access. Two scores would not suffice.

**Numerical cross-check.** We constructed within-group residual directions by three-dimensional cross products and orthogonalized the band polynomials again. The source and numerical projectors differed in operator norm by $2.26×10^{-10}$ for the old invisible subspace and $1.05×10^{-10}$ for the new directions. Across 7 tables including the original, zeros, other synthetic inputs and two projection changes, the maximum inverse recovery error was below $1.3×10^{-14}$. An initial inversion also applied a factor of 0.8 to the cubic coordinate, giving an error near 0.005. After checking the original formula we corrected the reconstruction script alone. For 6 mixed changes within the 56 dimensions, retaining only the projection onto 5 dimensions reproduced the new program’s full-change predictions to within $6×10^{-15}$.

**Usefulness.** Keeping 43 fitting rows, measure whole-curve mean squared error on the 6 newly observed curves in the second feedback. The directions were selected from both programs’ responses without using scores on those 6 curves. The host already knew the second main and alternative feedback for the actual fit on 49 rows.

| Training responses | First | Second |
|---|---:|---:|
| Original | 0.074314 | 0.067785 |
| New projection erased | 0.074314 | 0.072729 |
| New projection reversed | 0.074314 | 0.080664 |

With the 49 rows available at actual delivery, the second program scored 0.065373 and its own alternative 0.070430. We do not attribute all the differences to one operation.

## Uncertainties

A counterexample is direct copying. Returning all 344 readings unchanged would distinguish every input without understanding any law. Counts of new directions cannot rank cognitive levels. Distinguishability tells a later observer which pair of inputs to ask about. Whether the preserved information is useful requires other measurements and alternatives. The program changed after one feedback round, with no recorded principle hint. This can come from known tools, additional data, general feedback, computation or active composition. We lack the model’s internal learning history and a history of the same session without feedback. First visible change in code does not identify first understanding. Numerical probes depend on nonlinear plateaus, coordinates and scale. The invertibility proof applies only to this case. Very different frameworks can retain the same information.

## Open problems

Apply the same numerical detector to the first two programs of 12 students from the last two waves before interpreting gains and losses. After all submissions are sealed, test this case and any other passing cases on actual A and B. In both domains the earlier program must remain invariant to erasure and reversal within 0.0000001. Require the second program’s original-data error to be at least 10% lower than both changes in each domain for a practical gain. Only program controls for that later scoring ran here. Other programs could show only losses or no change at all.

| Use | Files |
|---|---|
| Usage, versions, source and limitations | `guide.md` |
| Prompts, replies, times, both notes and lessons | `exchanges.json`, `notes.json` |
| Both programs, digests and restoration | `programs.txt`, `reviewed.json`, `assemble.py`, `unpack.py` |
| 43 training rows, 12 development rows, 24 B inputs, original split digests and fitting interface | `inputs.json`, `panels.json`, `data.py`, `experiment.py` |
| Plan and digests after the numerical pilot and before finite changes | `plan.zh.md`, `lens-lock.json` |
| Numerical detector, adapter, primary and alternative results | `directions.py`, `probe.py`, `probe-L21.json`, `probe-L21-other.json` |
| Source-derived directions, inverse reconstruction and checks | `reconstruct.py`, `reconstruct.json` |
| Receipt times and replay at the actual data budgets | `history.py`, `times.json` |
| Deferred real extrapolation check, only control cases run here | `later.py` |
