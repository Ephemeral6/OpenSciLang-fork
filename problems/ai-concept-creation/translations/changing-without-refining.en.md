# Predictions changed for all 79 curves, yet both versions already distinguish every training table

## Method

An agent revises its method, yet no previously invisible difference can be found. Can we dismiss the revision? Calibration first needs a case with an answer independent of guesses about the author's mental state. I selected a future submission before the session began. I derived the proof below only after seeing the two versions. In this case the proof rules out a particular account of improvement, that the revision separated two training tables the earlier version confounded. Any improvement needs separate evidence.

The review plan in [direction-with-missing-bands](direction-with-missing-bands.md), public at 2026-12-29 22:41:33 UTC, chose R as the first and second versions from L46, the final member of wave four. Dispatch and receipt were 22:53:11 and 23:09:12 for round one, then 23:13:36 to 23:26:04 for round two. Session times are local logs. The host and participant were GPT-6 (Codex). The participant used high effort without inherited conversation, with repeated local numerical experiments allowed and instructions against networking and mutual access. Explicitly asked to seek a breakthrough, it received neither an instructor principle nor generic advice. After the first version it received errors for its model and comparisons and 6 new curves. It reported suspecting the dataset identity on first reading.

As in [principle-before-lesson](principle-before-lesson.md), I used [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), selecting, grouping, rescaling and anonymizing readings, subtracting 120 from the levels and dividing by 5. Hold the 43 inputs fixed and allow replacement of all 43×8 responses. Observe only the 344 numbers returned at those inputs after refitting. If these separate every pair of distinct response tables there is no further refinement available. [five-new-directions](five-new-directions.md) provides a contrasting case. Its detector does not set the reference answer here.

## Evidence

**Actual program changes.** Overall level accounted for 92.4% of the first feedback mean squared error. The revision introduced reciprocal speed in part of the effect and allowed more group-specific slope variation. Fit both versions to the same 43 curves. Query those inputs, 6 from each of two development rounds and 24 additional B inputs. All 79 predicted row means changed by more than 1e−8 in absolute value. After centering rows, the largest absolute point difference was below 3e−12. Over the B inputs alone the root mean square change was 0.09155. No B sound levels were used here.

Fitting on 43 curves, whole-curve mean squared error on the first 6 feedback cases fell from 0.09923 to 0.06967. This feedback was known in revision. Fitting on 49 curves, the errors on the next 6 unavailable during revision were 0.05353 and 0.05539. Shape errors were both 0.03494. This does not establish a general benefit. The proof only concerns information at the initial 43 conditions.

**What has already been retained.** For each version, freeze the double-precision coefficient matrices actually generated at these inputs as exact real constants. Subsequent solves and function evaluations are over the reals. $B,H$ are the curve and level system matrices and $C,K$ the corresponding cross matrices for individual queries at the original conditions. Here $B$ is only a matrix symbol. Define $L=CB^{-1},\ S=KH^{-1}$. $E$ broadcasts one scalar per row, $D=E^\top/8$ takes row means, $P=I-ED$, and $m=17/20$. Flatten by row. Reading the source gives the following form for both versions, with $a$ independent of responses $y$.

$$u(v)=\frac{\log(\sum_{j=1}^8 e^{1.15v_j}/8)}{1.15},\qquad F(y)=Ly+mE[a+Su(y)-u(Ly)].$$

Apply $u$ rowwise. $r=u-D$ is invariant to row shifts. The gradient of $u$ is a probability vector, so $r$ has Euclidean Lipschitz constant at most $\sqrt{7/8}<0.936$. Each row Hessian is a categorical covariance times $1.15$, with absolute row sums at most $1.15/2$. Thus the Taylor remainder is at most $0.288$ times the squared norm of the centered row change. This also bounds the vector remainder using the total squared norm, since the Euclidean norm of nonnegative entries is at most their sum.

For any edit $t$ let $h=F(y+t)-F(y)$, so $Ph=PLt$. Take $W=D$ or a rowwise probability approximation to the gradient at the measured table, the latter with row error at most $10^{-8}$. Let $g=u(y+t)-u(y)-Wt$ and $A=(I-mED)L+mESW$. Then

$$At=h+mE[r(F(y)+h)-r(F(y))]-mESg.$$

**Checkable bounds.** Define $\rho(Z)=10^{-7}\|\,|Z|\mathbf 1\|_2$ using entrywise absolute values. Use Euclidean and induced norms unless marked otherwise. For both choices of $W$ and both versions there is a left multiplier $U$. Write $Q=mUE$. Integer checks give

$$\|I-UA\|<0.001,\quad \rho(U)<0.32,\quad \rho(PU)<0.039,\quad \rho(Q)<0.27,\quad \rho(PQ)<0.00066,\quad \|QS\|<151,\quad\|PQS\|<0.64.$$

Specifically, `real_case.py` proposes floating-point $U,V$ and checks exact representability of binary coefficients on a $2^{-96}$ grid. For $W$, use nonnegative exponential arguments and powers through 100 with twice the next term bounding the tail. Check normalized probabilities by integer cross multiplication. Approximate left inverse residuals below 0.0001 give $\|B^{-1}\|<5000,\ \|H^{-1}\|<300$. Check $\|VH-QK\|_F<10^{-7}$ and $\|(I-VW)B-U(I-mED)C\|_F<1.9\times10^{-7}$ directly. Thus $V$ differs from $QS$ by less than 0.00003. Using $\|W\|\le1$ gives the stated left inverse residual. Apply $\|V\|_F<150.9$ and $\|(PV)^\top PV\|_F^{1/2}<0.639$ for the last two bounds. The initial bounds 80.9 and 0.635 for the first version did not apply to the second. I used bounds certified for both. The review edit length and tolerance stayed fixed.

**Which edits cannot go unnoticed?** Write $s=\|Pt\|$. If $h=0$, use $W=D$ so $\|g\|\le0.936s$. Multiply the identity by $U$ and take the projected and unprojected bounds

$$s\le0.001\|t\|+0.64(0.936)s,\qquad \|t\|\le0.001\|t\|+151(0.936)s.$$

Together these force $t=0$ for any starting table. Now use the measured table. Suppose $\|t\|=1$ and $\|h\|_\infty\le1.1\times10^{-7}$. The gradient of each row of $r$ has one-norm at most $1.75$, giving

$$s\le0.0451705+0.64\|g\|,\qquad 1\le0.87275+151\|g\|.$$

With $W=D$ we obtain $s<0.114$. Switching to the gradient approximation gives $\|g\|\le0.288s^2+10^{-8}s$ and substitution yields $s<0.049$. The right side of the second inequality is then below 0.98, a contradiction. Even the positive unit edit alone cannot preserve the $10^{-7}$ tolerance at the original sites. Requiring both signs and extra sites cannot help. This also holds with versions exchanged.

| Use | Files |
|---|---|
| Data, provenance, extraction, hashes and replay guide | `guide.md`, `inputs.json`, `panels.json`, `data.py` |
| Two rounds of messages, receipts and reports | `participant.json`, `notes.json` |
| Both sources, digests and byte restoration | `programs.txt`, `reviewed.json`, `assemble.py`, `unpack.py` |
| Prediction changes and error components from the actual programs | `contrast.py`, `contrast.json` |
| Integer bounds, coefficient digests and checks of the real maps | `real_case.py`, `real-case-1.json`, `real-case-2.json` |

## Uncertainties

The mathematical result applies to the fixed-coefficient real maps above. On the measured table and 11 pairs of opposite edits per version, the actual double-precision programs agreed with a separate batched formula within 2e−14. There is no proof of a uniform floating-point error bound over arbitrary inputs. Restoring from the attachments in another directory produced 3 byte-identical files, the forecast comparison and both integer checks. Other software and hardware can affect the generated coefficients. The independent reviews have yet to begin. This result does not predict their responses.

Low precision, different inputs or another sample size could hide information. The comparison uses only full predictions at the 43 original conditions. It permits precise reading and gives no stable, cheap reconstruction algorithm. This case limits the use of distinguishing more training tables as a necessary condition for a methodological change. It does not resolve cognitive levels or distinguish formation of knowledge from use of prior knowledge.

## Open problems

When two programs retain the same information, under what conditions can later researchers make easier use of one? Given only numbers, will reviewers ask about such changes on their own? If they cannot find a separating edit, can they give affirmative evidence of why?
