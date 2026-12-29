# A 71.09-point teaching advantage by the deadline leaves the leader after extra time undetermined

## Method

In G4-A from [named-models-teaching-gap](named-models-teaching-gap.md), if assisted sessions deliver on time and free exploration times out, timely delivery and eventual discovery can give different answers. What can the released records alone establish about the advantage under continued exploration? I then ask what evidence to save when even the principle and the quantity to measure are initially unknown to the host.

**Fresh counts.** I read `g4a_p11_manifest_5w.json` and `g4a_p11_results.jsonl` from [PR 1551](https://github.com/ai-native-research/OpenSciLang/pull/1551). I checked the manifest digest, used each vocabulary and permutation to recompute all 45 demonstrations and 8 held-out keys in each of 5 worlds, then checked the 64 prompt digests, return statuses, predictions and correct counts from 4 evaluated worlds. I did not run the supplied scorer or call Gemini again. I excluded the unrun 5th world. This study addresses the G4-A delivery outcome only and leaves the other studies, intervals and sequential statistics unchecked.

Each condition covers 4 worlds and 4 configurations with 8 items per unit, totaling 128 items. The original 660-second score counts undelivered units as zero. T3 supplies intermediate labels, T0 permits free exploration. Let $c_3,c_0$ denote their observed correct counts and $m_3,m_0$ their missing item counts due to timeout. Consider one continuation policy that locks delivered answers and extends only timeouts, with the same held-out items. Allow each missing item any result from 0 to 1 without assuming random missingness. The eventual sample difference T3 minus T0 must be in

$$
[(c_3-c_0-m_0)/128,\ (c_3-c_0+m_3)/128].
$$

Both endpoints are attainable without further restrictions on completion scores. Supposing that all remaining free items would be correct and all remaining taught items wrong gives the left endpoint. Reversing those results gives the right endpoint. Both completions are compatible with every observed response at the deadline. No probability distribution on the actual models' continuations is assumed.

## Evidence

| Condition | Delivered /16 | Observed correct | Missing items | Correct-count range with delivered answers locked /128 |
|---|---:|---:|---:|---:|
| T0 free | 4 | 1 | 96 | 1–97 |
| T1 structural cue | 12 | 68 | 32 | 68–100 |
| T3 intermediate labels | 13 | 92 | 24 | 92–116 |
| C flawed hint | 4 | 4 | 96 | 4–100 |

- The deadline difference is $91/128=0.7109375$. Correct-count differences by world are 24, 17, 32, 18 out of 32 each. The two-sided absolute sign-flip tail is $2/16=0.125$, consistent with the original.
- When only missing answers can continue, the sample gap spans $[-5/128,115/128]$, or −3.91 to +89.84 percentage points. If free exploration gains 72 more correct items upon continuation than teaching does, the gap becomes $19/128$, below 15 points.
- Among the 3 high-reasoning configurations all 12 T0 units timed out. T3 completed 9 units with perfect returned answers. The same calculation gives −25 to +100 points. Both arms returned in full for Neon low reasoning, fixing the difference at $19/32$ without extending its responses.
- T1 already discloses compression to an intermediate state, quadratic-residue pairing, multiplication and a nonlinear shift. T3 shows intermediate labels per demonstration. Even without timeouts, the kinds of information differ. The raw inputs already reveal the modulus and non-additive separability. There were no computing tools or requirements to define questions or correct a teacher on a separate empirical system.

The new attachment `recount.py` uses the Python 3.12 standard library. Run `python recount.py` in its folder to access the original record's sibling files. Data are from the cited record's CC BY 4.0 attachments.

## Uncertainties

These are logical bounds for fixed observations and one continuation policy. They are not confidence intervals. If everyone can retry or use new tools and external materials, delivered responses can change and these bounds no longer constrain that alternative. No continuation was observed. All four configurations are in the Gemini family. Waiting time does not identify reasoning depth. Correctness cannot establish creation and timeouts cannot rule it out. The original already acknowledges the timeout and tool limitations.

## Open problems

**Leave the question itself open.** I have separately started a study with real observations. First 3 sessions see an anonymous multichannel sequence and propose a measurement, a predictive principle, an ablated control and a falsifiable consequence themselves. There is no question bank or supplied correct principle. An additional 1 session uses familiar methods to choose an easy question. Local programming, self-testing and one round of later-period feedback are allowed. The first participant by position was designated in advance as the donor. Fresh sessions receive the donor's question alone or the question and a teaching note. Outcomes at later times and another location can be checked without first requiring the host to understand the principle.

`protocol.zh.md` is the local plan from before exploration. `first_lock.json` records digests of programs, lessons, questions and notes for 4 initial submissions and of host material. The ordinary-method control and teaching allocation were added after the main plan. Initial submissions and validation feedback have been seen and teaching has begun. Held-out scores have not been computed at publication of these digests. This is a pre-holdout commitment, not public preregistration before exploration. Submissions, feedback, unsuccessful candidates and independent checks should follow. If familiar methods pass, the score can establish checkable consequences alone. If free sessions independently formulate the same principle, the claim of autonomous inability here must be abandoned.
