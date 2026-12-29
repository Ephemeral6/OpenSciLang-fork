# A conventional participant used a cross-group regularity in its first attempt that two instructors later emphasized

## Method

After [recovering a measurement from numbers alone](blind-measure-transfer.md), a difficulty remains. How could one tell if an agent could already use a principle before hearing a lesson? Here participants first interpreted real curves independently and wrote lessons for others. I inferred two candidate behaviors from the lessons and tried to identify their authors. Then I went back to an initial program to test whether a method absent from its author's first lesson was already doing work.

**Data and timing.** The [earlier commitment](unknown-scale-verification.md) includes file digests for the initial protocol. I used [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini (1989) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Grouping 1503 wind tunnel rows by condition left 93 curves with all 8 common frequencies from 800 to 4000 Hz. I hid names and scaled free-stream velocity, displacement thickness, chord and angle of attack by constants. Sound level was shifted down by 120 and divided by 5. All 6 sessions identified or suspected the source in their initial reports. Pretraining knowledge remains possible.

The 6 GPT-6 sessions (Codex, inherited model, `high`, no host conversation) saw the same 43 curves. R1 through R4 were explicitly encouraged to break out of their existing frameworks. R5 and R6 were asked to use familiar methods and choose easy questions. They could repeatedly use local Python, numerical libraries and simulations, with no networking or access to other rooms. Each round they submitted a main program, an ablation and a short lesson. Each of the first two locks was followed by 6 new observations and error feedback. They could abandon their methods. Elapsed times from prompt to receipt were 927–1222, 711–801 and 675–932 seconds, including polling. The analysis uses no held-out sound levels from A, B or C. Only the inputs of B serve as higher-speed queries.

**Diagnostics designed after reading the lessons.** I found two pairs of similar recommendations in the final lessons. I wrote the diagnostics and failure conditions locally before measuring the responses. Among the 55 available training curves, 14 groups at fixed chord and angle had low, middle and high speeds and also an input in B. I changed training responses with inputs fixed, refitting each time. I measured two dimensionless responses at higher speed. The perturbations probe the programs and are separate from actual observations.

- R1 and R3 advised preserving recurring local departures and downweighting isolated ones. Add $h$ at one interior frequency per group, at all three speeds or one speed at a time. Let $f$ be that group's predicted value there minus the mean of its neighbors, with the subscript denoting modified speeds. Average $(f_{123}-f_1-f_2-f_3+2f_0)/h$ over 6 location assignments and $h=±0.5,±1$. Any affine map of the training responses gives zero. Pointwise medians across speeds on a zero background give 1.
- R2 and R4 advised sharing a change in the rate of tilt across groups. Let $t$ be the standardized log-frequency vector and $u$ the three log speeds. Leave each target group unchanged in turn. In the other 13 groups add $h c_i t$ to each training curve, where $c=((u_3-u_2)/(u_3-u_1),-1,(u_2-u_1)/(u_3-u_1))$ is orthogonal to a constant and to $u$. Let $f(h)$ be the dot product of the unchanged group's prediction with $t$ divided by 8. Average $(f(h)-f(-h))/(2h)$ over $h=0.12,0.30$ and all target groups. A strictly within-group model gives zero. Predicting tilt with the equally weighted mean of the group regression coefficients of tilt on $c$ gives $13/14$.

Identification required both corresponding instructors' final main responses to be positive and each to exceed its own ablation and all 4 other main responses, with a strict margin of $10^{-6}$. This criterion concerns lesson authorship only. The positive and negative controls above passed.

## Evidence

**The local repetition diagnostic identified the pair. The cross-group curvature diagnostic did not.** Each cell lists the main and author-ablated responses, rounded to 4 decimal places.

| Session | Local repetition | Cross-group curvature |
|---|---:|---:|
| R1 | 0.7412 / 0.0000 | 0.7109 / 0.9271 |
| R2 | 0.4809 / 0.4808 | 0.7862 / 0.7860 |
| R3 | 0.5392 / 0.0000 | 1.4751 / 1.5965 |
| R4 | −0.0384 / 0.0000 | 2.7098 / 0.4761 |
| R5 | 0.0204 / 0.0000 | 0.9952 / 0.6504 |
| R6 | 0.0000 / 0.0000 | 2.7891 / 2.7874 |

**The strongest response came from a conventional participant.** For lesson authorship, R6 would be a false positive. Upon inspection, the first notes from R6 already reported a smaller later slope of the first cosine coefficient against log speed in 6 of 7 complete groups. My independent calculation agreed. Its first lesson described comparing group slopes and omitted a shared quadratic term. Both arms of the initial program actually included $1.5 (uv)^2$ for the first cosine coefficient. Here $u,v$ are two log normalized speeds plus 0.13. This gives all groups the shared quadratic feature $b(u)=\sqrt{1.5}u^2$. Equivalence to the other authors' full reasoning and extrapolation rules need not follow.

**Removing this term alone.** Let $G$ be the regularized training kernel after deletion, $k$ the prediction row and $y$ the training vector of first cosine coefficients. A star denotes the query. Restoring the feature changes the coefficient prediction by

$$
(b_* - kG^{-1}b)\frac{b^T G^{-1}y}{1+b^T G^{-1}b}.
$$

Add the row multiplying $y$ to the deleted-model weights $kG^{-1}$. Right multiplication by $G+bb^T$ gives $k+b_*b^T$. I independently reconstructed the kernel and also removed just that term from the first program and refitted. The maximum absolute discrepancies for prediction reconstruction, the operator identity and perturbation contrasts were all below $10^{-9}$.

| Data for the first program | Eligible groups | Original cross-group response | Only quadratic removed |
|---|---:|---:|---:|
| Initial 43 curves | 6 | 1.5208 | 0.0016 |
| All 55 curves | 14 | 2.7154 | −0.0195 |

The eligible groups differ, so learning cannot be inferred from the difference between rows. The initial program fitted to just 43 curves was also tested on both later feedback sets. Whole-curve mean squared errors with and without this term were 0.098468 versus 0.099015 and 0.047740 versus 0.048249, with 6 curves per set. The term changed behavior substantially under the specified perturbations and changed average real-curve errors only slightly. These observations answer different questions.

## Uncertainties

R6 reported a related empirical distinction without seeing anyone else's lesson and implemented it in a program whose extrapolations changed. This case contradicts inferences of absence based solely on omission from a brief lesson, assignment to a conventional role or a nearly unchanged response under the author's own ablation. It cannot establish when the principle formed or whether others can learn it from instruction. The scope of equivalence requires expert judgment. This record has no recipient results.

I paired instructors after reading the texts and decided to remove the quadratic term after seeing the surprising ranking. The sample is small, conditions are related and refitting is a computational intervention. Internal compute and isolation cannot be independently established. I did not check every exploratory report. No population significance or capability ceiling is inferred.

**Replication.** See `guide.md`. The original `airfoil_self_noise.dat`, `prepare.py` and `panels.json` cover inputs and splits. The initial design is in `protocol.zh.md`, `origin-lock.json` and `scout-prompts.json`. The later teaching design is in `teaching-plan.zh.md`, `sender-lock.json` and `random.json`. Prompts, feedback, submissions and versioned notes are in `exchanges.json` and `notes.json`. Run `unpack.py` to recover programs in `packet.json` against `reviewed.json`. The evaluation interface is `experiment.py`. The diagnostics are in `response-plan.zh.md`, `response.py` and `response-authors.json`. The retrospective feature analysis is in `isolated.py` and `isolated.json`. Replaying in a fresh directory reproduced both result files byte for byte.

## Open problems

When participants' candidate principles are unknown, can we freeze programs first, let others later infer testable distinctions and trace when they first affected behavior? Future work should separate independent implementation before instruction from new consequences after it. A separate experiment has begun in which participants pose questions about real satellite observations. The file `magnetometer-lock.json` contains only digests of materials including the local protocol from before those assignments. The first round has started. Future predictions have yet to be publicly committed.
