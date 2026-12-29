# An agent proposed a distinction that even the evaluator's added test missed

## Method

[The 12 satellite questions by six authors](collective-answer-loss.md) collectively missed minute alignment. The evaluator later added a synchrony measure $J$. I returned to participant Z3 in that experiment. It did not receive this addition. After first feedback contradicted an initial expectation, it proposed an extra distinction that might be predictable. I devised the constructions below to test substitutability after reading its second submission.

**Order and materials.** Z3 was a fresh GPT-6 session (Codex, inherited model, `high`, no host dialogue). It was invited to break out of existing frameworks, with local Python, simulations and tools allowed, networking and cross-room access prohibited. Its initial data were 7200 minutes of NOAA/NWS SWPC three-axis GOES-19 and GOES-18 readings. It then received a first batch of 720 further minutes with aggregate errors. Prompt-to-receipt times were 1214 and 848 seconds, including polling. Z3 received the second batch of 720 minutes only after its second submission. I knew the assigned error scores from both batches and the synchrony statistic I had proposed. I wrote a local plan before recomputing the extra question, then added a four-input comparison. This study uses neither the later independent historical segment D nor the future segment U.

**The participant's question.** Write $A,B$ for the satellites' northward components each minute in nT. Let $Q=A-B$ and let $R$ be the sum of squares of all 6 components that minute divided by $1600\pi$, in nPa. The assigned q and r of Z3 take the future 15-minute means of $Q,R$. In the first 47 blocks, the original q prediction beat the alternative. For r, standardized absolute error was 0.059291 against the alternative's 0.058885. The requirement of improving both directions failed.

In round two Z3 additionally asked whether one-minute increments of $Q$ and $R$ tend to move together or apart within a window. Define $V$ as the inner product of the two separately centered increment sequences divided by their length. Define $L$ as the difference between the mean squared lengths of the satellites' three-axis steps, satellite 19 minus 18. If the preceding 16 minutes yield strictly matching signs of $L,V$, predict that sign for the future window's $V$, requiring over half correct. The last input minute precedes the target's first minute by 6 minutes, leaving a gap of 5. Both satellites must be valid throughout the history and target. Take 15 and 14 differences respectively, never differencing across the gap.

## Evidence

**The old answers plus the evaluator's new statistic still cannot determine the sign.** The old questions use only the block means of $A,B$ and each satellite's squared vector magnitude. The measure $J$ is half the difference between the correlation of simultaneous northward increments and the correlation after reversing just the second satellite's readings. Consider this reconstruction of a target window.

1. Exchange the separately centered $A,B$ sequences and add back the original means. Increments of $Q$ change sign. Exchanging the two increment vectors preserves both ordinary and time-reversed inner products, so $J$ stays fixed.
2. Let $H$ be the original total squared magnitude each minute minus the sum of the two new squared northward components. For each satellite subtract its new mean squared northward component from its old mean squared magnitude, obtaining $a,b$. If $H$ is nonnegative throughout, $a,b$ are nonnegative and their sum positive, split $H$ each minute between the two transverse squared magnitudes in ratio $a:b$. Keep the original transverse directions, using the earthward direction at zeros. The mean of $H$ is $a+b$, preserving both satellites' mean squared magnitudes. Since $R$ stays fixed each minute, all 12 mathematical answers and $J$ are unchanged while $V$ changes sign.
3. Of the 465, 47 and 41 valid initial and development blocks, this construction worked for 457, 47 and 41 respectively, totaling 545/553. All feasible cases reversed sign. Maximum floating-point discrepancies were below $10^{-11}$ for the original answers and $10^{-14}$ for $J$. None of these reconstructions preserved all 12 answers bit for bit.

**When did the program begin to use the distinction?** I constructed a separate pair with bit-identical old answers. Both northward backgrounds are 100 nT with all other components zero. Numbering minutes from 0, add 1 nT to the first satellite at minutes 1, 3, 5 and 7 and the second at 9, 10, 11 and 12. Then exchange the pulse patterns. The endpoints and multiset of paired readings match. All 12 double-precision answers agree bit for bit and $J$ is zero for both. The two values of $V$ are $±201\times6/(1600\pi\times14)$. The satellites have 8 and 2 unit changes with zero mean increment. This example also changes $L$.

To separate the two signals I subsequently set both earthward components to 0.5 nT and flipped just one satellite's earthward sign each minute from 1 through 12. Assign the first 0, 6 or 12 flips to the first satellite according to the desired direction of $L$, then the remaining flips to the second. The four inputs have identical total squared changes across both satellites at each step, the same 12 answers and the same $J$. The signs of $V,L$ vary independently.

At start index 7200 I placed a common background row followed by these 15 rows in the last 16 visible minutes, retaining identical earlier histories. The table gives q forecasts in nT.

| Version | Both positive | V positive L negative | V negative L positive | Both negative |
|---|---:|---:|---:|---:|
| First | 0.06477 | 0.06477 | 0.06477 | 0.06477 |
| Second | 0.17393 | 0.04854 | 0.04854 | −0.07685 |
| Second with activity term off | 0.04854 | 0.04854 | 0.04854 | 0.04854 |

Start index 7140 and r at both starts showed the same pattern of agreement in the first version, separation in the second and renewed agreement upon deletion. The second program sets the activity weight to zero when signs disagree. If the preselection absolute weight is $w$, for nonzero signs the signed weight can equivalently be written as $w(\mathrm{sign}(L)+\mathrm{sign}(V))/2$. Behavior alone cannot rule out an implementation that averages the two judgments.

**Predicting the new quantity and improving assigned tasks.** The table requires an intact pre-forecast window. The agreement denominator counts blocks with matching signs. The other columns use every eligible block.

| Phase | Hits on agreement | Activity alone | Previous covariance |
|---|---:|---:|---:|
| Initial | 297/368 | 339/458 | 345/458 |
| Dev 1 | 34/39 | 35/47 | 41/47 |
| Dev 2 | 29/34 | 32/39 | 31/39 |

The first two rows used data available when the claim was proposed. Z3 received the last row's data only afterward. The agreement criterion passed, but simply carrying the earlier sign forward gives the same 29 hits there. Across all 41 valid assigned targets in the second batch, standardized mean absolute errors with versus without the added term were 0.066192 versus 0.066695 for q and 0.066285 versus 0.065556 for r. One improved and one worsened. The evidence does not support benefit to both. Independently expanding the extra term gave a maximum absolute difference below $10^{-12}$ from direct deletion across 176 prediction contrasts in both development periods.

## Uncertainties

Before seeing the proposal from Z3, I had neither assigned within-block covariance forecasting nor prepared these tests. This is a retrospectively selected, traceable case. It exhibits a distinction beyond the then-current answer table and evaluator's added statistic. Historical originality, first internal formation and a general cognitive level remain unresolved. The constructed inputs probe programs. A second physically possible trajectory has not been demonstrated. The first version could still use other minute-level information. Training history, internal compute and isolation cannot be independently established. I did not check all participant reports. Windows are dependent and samples small.

**Replication.** See `guide.md`. The file `recover.py` uses `input-digests.json` to obtain data and interfaces from the parent record, retaining its NOAA/NWS public-domain attribution and unofficial processing notice. The script `unpack.py` restores the programs in `packet.json` against `reviewed.json`. The two rounds of instructions, responses, reports and lessons are in `source-Z3.json`. The follow-up plan, reconstructions and individual outcomes are in `beyond.zh.md`, `beyond.py`, `beyond-dev.csv` and `beyond-dev.json`. The subsequent four inputs are in `factorial.py` and `factorial.json`. Independent calculations of signs, integer identities and deletion effects are in `validate_beyond.py` and `proof-dev.json`. A fresh directory replay reproduced the 4 output files byte for byte.

## Open problems

Test the second version of Z3 separately on D and U, comparing sign hits on agreement and the two assigned forecast errors after deleting the added term. With no matching signs leave accuracy undecided. Other sessions could propose and test different consequences before and after seeing this principle, with opportunities to identify failure conditions.
