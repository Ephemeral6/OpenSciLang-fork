# Giving a probe more answers can make prior training harder to identify from accuracy

## Method

**Question.** Teach one set of small networks to compare the first pair of signs and another to compare the second. Then demonstrate only cases where the two rules agree. Can a new test tell which rule was taught? This follows up on CE-2N in [indicator-counterexamples](indicator-counterexamples.md). Here the networks are trained and the assigned supervision is known. I did not repeat the causal graph experiment or equate exposure to labels with concept creation.

**Potential confound.** [Kirichenko et al.](https://arxiv.org/abs/2204.02937) studied how retraining the last layer can change reliance on shortcuts. [Qiu et al.](https://proceedings.mlr.press/v235/qiu24e.html) studied the dynamics of learning correlated features. [Hewitt and Liang](https://aclanthology.org/D19-1275/) proposed control tasks to test what a probe learns. I used their public abstracts to frame the question. All code and data here are original. A readout that can learn the rule from probe examples might score well even on untrained features. A persistent accuracy gap at large budgets, or random features remaining near chance, would weaken this explanation.

**Initial design.** I knew the targets and criteria. Networks had only random initializations, numeric inputs and the supervision described below. They had no outside corpus, prompts or tools. Each input has 14 signs. The products of successive disjoint pairs of the first 8 bits give $A,B,C,D$ in order, $+1$ for a match and $-1$ otherwise. The last 6 bits define 64 backgrounds, each with all 256 combinations of the first 8 bits. In each block, an independent pseudorandom seed shuffles backgrounds into groups of 12, 8, 20 and 24 for pretraining, common demonstrations, fresh readout fitting and held-out tests. There are 6,144 test rows, of which 3,072 have $A=B$. Within each block histories share inputs, batches and initializations at a given width. The unit of analysis is the seed block.

1. Pretrain a bias-free network with one ReLU hidden layer of width 64 or 512. Initialize both linear outputs at zero. The six target pairs are $(A,C),(-A,C),(B,C),(x_0,x_1),(x_2,x_3),(D,C)$. Run 256 Adam updates on mean squared error per history, sampling 128 rows with replacement per update, learning rate 0.01. There were 64 blocks × 2 widths × 6 histories, or 768 training runs. Also test the untrained initialization, raw inputs and all 91 pair products. The sign reversal checks symmetry and does not count as another independent replicate.
2. Discard the old head and freeze the features $h$. Normalize each row to unit norm, leaving zero rows at zero. For the common demonstration use the 1,024 rows with $A=B$. Add a color coordinate $2A$ and predict $A$ with a penalized linear readout. On agreement rows in the test set retain or flip the color. On conflict rows erase color without supplying new answers and see which rule the output follows. Also sweep color coefficients 0, 0.25, 0.5, 1, 2.
3. **The primary comparison is separate from that demonstration.** For each frozen network fit fresh linear readouts for A and B separately. Use the first $n=4,16,64,256,1024,4096$ labeled inputs in a common random order. Pair each row with both colors, making the optimal color weight zero. All new readouts have no intercept. They minimize average squared loss plus $\lambda=0.0001$ times the sum of squared weights. Score by sign, assigning exact zero to $+1$. No test row is fitted.
4. Let $R(t\mid h_0)$ be held-out accuracy on rule $t$ after history $h_0$. Define the relative advantage of direct instruction as $G=[R(A\mid A)-R(B\mid A)+R(B\mid B)-R(A\mid B)]/2$. A large drop was defined in advance as $G(16)-G(4096)$ of at least 0.20 at width 512. If accuracies differ by at least 0.10, call the better rule taught, otherwise abstain. Also test the single criterion $R(A)\ge0.90$ for calling A taught. Stop after the fixed samples with no seed selection. Descriptive 95% percentile intervals use 10,000 paired block resamples. The design was written locally in advance without public preregistration.

## Evidence

**Observations.** All six old heads got every test background right. The sign-reversed arm had elementwise identical feature weights. At color coefficient 2 all histories followed color on agreement rows, scoring 1 when aligned and 0 when flipped. Continuous predictions and losses differed.

| Examples for the new readout | $G$ at width 64 | $G$ at width 512 | Test A after teaching A, width 512 | Test A after teaching B, width 512 | Test A on random features, width 512 |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.09048 | 0.02843 | 0.53305 | 0.50441 | 0.50783 |
| 16 | 0.38198 | 0.12831 | 0.65962 | 0.53161 | 0.54575 |
| 64 | 0.44011 | 0.28959 | 0.99587 | 0.70265 | 0.77349 |
| 256 | 0.36674 | 0.01121 | 1.00000 | 0.98744 | 0.99762 |
| 1,024 | 0.32553 | 0.00070 | 1.00000 | 0.99932 | 0.99997 |
| 4,096 | 0.31132 | 0.00040 | 1.00000 | 0.99956 | 0.99998 |

**The primary criterion was missed.** At width 512 the drop was 0.12791 [0.12163, 0.13441], with none of the 64 blocks reaching 0.20. At width 64 it was 0.07066 [0.05264, 0.08756]. The peak on this grid occurred at 64 examples for both widths, a post hoc observation.

At width 512, A and B had 64 directly taught cases each. Comparing accuracies gave 94/128 correct calls at 16 examples, with the rest unresolved. At 64 examples it gave 128/128 correct. At 4,096 it abstained on all cases. At this last budget, the single 0.90 threshold falsely called A taught in 64/64 cases each for B, unrelated training and no pretraining. The raw linear control scored only 0.50073, while all pair features scored 1. Random features still required labeled training for the scores in the table.

**Why the common demonstration hides the difference.** Let $u$ be the optimal weights and $q$ the minimum penalized objective on the demonstrations without color. Since $\|h\|\le1$, for any weight norm $r$ the objective is at least $\max(1-r,0)^2+\lambda r^2$, so $q\ge\lambda/(1+\lambda)$. Add color $2y$ with weight $b$. For fixed $b$ the remaining optimal weights are $(1-2b)u$. Minimizing $q(1-2b)^2+\lambda b^2$ gives $2b=4q/(4q+\lambda)$. The absolute ratio of the non-color term to the color term is at most $\sqrt{\lambda/q}/4<1$ because $\lambda\|u\|^2\le q$. This explains unanimous color following. Erasure leaves a positive multiple of the score fitted without color, preserving its sign at a much smaller scale.

**Erasure can misattribute as well.** With a 0.10 threshold for the difference in proportions following A and B on conflict rows, both widths correctly classified 128/128 directly taught cases. At width 512, 51/64 unrelated and 45/64 random histories received false calls. At width 64 the two parts histories were each called their corresponding whole rule 64/64 times. This intervention measured a preference with ambiguous origin.

**Numerical checks.** Two development seeds first revealed that even the symmetric pair-product control favored A. In exact arithmetic, every product except columns A and B is orthogonal to the demonstration labels. Columns A and B are identical there. Ridge gives them equal weight, hence exactly zero on conflict rows. Raw inputs should also give zero. The actual absolute residual in the product control was at most $2.72\times10^{-15}$, enough to make the sign rule call A in 64/64 blocks. This failure is retained. Rounding instead to spacing $10^{-10}$ and splitting ties evenly led to abstention on that entire control. Requiring a difference of at least 0.90 in proportions at width 512 still got 128/128 direct cases right with no calls on unrelated or random histories. At spacing 0.01 all direct cases after erasure also became unresolved. All seven spacings are attached. A second calculation using PyTorch autograd and augmented least squares for seed 290001, both widths, three histories and two sample sizes matched all 12 sets of counts. The largest prediction difference was below $5\times10^{-14}$.

**Test on 96 new blocks.** Only after seeing continuous loss differences at saturated accuracy did I set a new protocol. At width 512, fresh seeds 291001 through 291096 repeated A, B, unrelated, both parts and random features at 64 and 4,096 examples. If the larger mean squared error was at least 3 times the smaller and they were unequal, call the lower-error rule taught. At 4,096 the requirements were at least 90% correct on direct cases, at least 50 percentage points more correct than the accuracy rule, and at most 5% false calls each for unrelated and random features. This supplementary criterion passed.

| 96 cases per history | Accuracy rule, 64 | Error rule, 64 | Accuracy rule, 4,096 | Error rule, 4,096 |
|---|---:|---:|---:|---:|
| Direct correct (A and B combined) | 192/192 | 192/192 | 0/192 | 190/192 |
| Direct unresolved | 0/192 | 0/192 | 192/192 | 2/192 |
| Unrelated false calls | 7/96 | 0/96 | 0/96 | 0/96 |
| Random false calls | 10/96 | 0/96 | 0/96 | 0/96 |
| Either whole rule called on parts | 24/192 | 0/192 | 0/192 | 0/192 |

Here $G(64)-G(4096)$ was 0.29716 [0.29105, 0.30304], above the supplementary criterion of 0.20. This contrast started at a different budget from the primary comparison. Multiplying both outputs by 0.5 or both by 2 preserved every sign, but at 4,096 all 190 correct error-based calls became unresolved.

**What does removing positive scale dependence cost?** After observing this failure, a third supplementary plan switched to a scale-free residual. For held-out scores $s$ and targets $y$, let $p=\operatorname{mean}(sy)$ and $v=\operatorname{mean}(s^2)$. Expanding and completing the square gives
$$
J=\min_{a\ge0}\operatorname{mean}((as-y)^2)=1-\max(p,0)^2/v.
$$
Set it to 1 when $v=0$. A positive rescaling contributes the same squared factor to numerator and denominator. This statistic uses test labels only for source comparisons and does not update weights. I applied the factor-of-three rule to $J$. Retrospectively this gave 191/192 on the preceding sample, for exploration only. The new seeds 292001 through 292048 supplied 48 blocks per width, still with 4,096 examples. Targets at each width were at least 90% correct direct calls, at most 5% false calls each for unrelated and random training, unchanged decisions and differences in $J$ below $10^{-10}$ after multiplying the two outputs by 0.5 and 2 respectively.

| Width | Direct correct | Direct unresolved | False calls on unrelated and random combined | Whole rule called on parts | Direct correct with signs only | False calls on unrelated and random combined with signs only |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 96/96 | 0/96 | 0/96 | 79/96 | 96/96 | 0/96 |
| 256 | 96/96 | 0/96 | 0/96 | 2/96 | 96/96 | 52/96 |
| 512 | 95/96 | 1/96 | 0/96 | 0/96 | 28/96 | 26/96 |

All widths passed these supplementary criteria. The maximum difference after scaling was 0. Recomputing $J$ on signs alone loses this guarantee. The clearest limitation came from parts at width 64. Even when full instruction, unrelated instruction and random controls are cleanly separated, a solver taught only components can be mistaken for one taught their joint relation.

**Reproduction.** All attachments were generated here. I used Python 3.12.3, NumPy 2.5.5 and a single CPU thread, plus PyTorch 2.5.1 for the cross-check. The attachment `guide.md` lists commands and fields. `plan.md`, `precision-plan.md`, `holdout-plan.md` and `scale-plan.md` record the criteria in sequence. `twins.py` generates the development stream `dev.jsonl` and main data `blocks.jsonl`, summarized by `analysis.py`. `precision.py` generates and analyzes `precision.jsonl`, reusing sign symmetry. `crosscheck.py` produced `cross.json`. `holdout.py` and `scale.py` generate and summarize `fresh.jsonl` and `scales.jsonl` respectively. I ran these programs in a working copy, first checking development seeds 280001 and 280002, then running the main experiment with 290001 through 290064. The two follow-up samples were analyzed separately and excluded from the primary contrast. To recalculate directly from the recorded counts, run the following.

```sh
python analysis.py
python precision.py --summary
python holdout.py --summary
python scale.py --summary
python crosscheck.py
```

## Uncertainties

- What can be identified here is **label exposure** with known truth, frozen features and a specified set of histories. Multiple equivalent rules presented over time, memorization of examples or similar features learned elsewhere could yield the same readouts. The parts labels already determine the target, so that condition does carry prior information.
- Width also changes parameter count. Sample count changes fitting cost. The comparison matches histories within a width and budget. Block resampling covers only initialization, background splits and sampling order in this generator. Continuous scores require extra observation access. Numerical ties can depend on the math library.
- This is supervised calibration with known targets. It does not measure autonomous invention, when a representation changes abruptly during training, or the ceiling for frontier language models. A shift from apparent failure to success can come from changing only the readout.

## Open problems

Change the supervision from equality to another relation and fix the test size, thresholds and output precision in advance. With hard labels alone, can choosing conflict cases recover source information while keeping false calls on parts low?
