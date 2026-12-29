# Even with all outcomes checked, every forecast pair can reverse if the future scale is unrestricted

## Method

If evaluators do not yet know what a later framework will value, how far can they get by checking observable consequences now? [blind-consequence-cost](blind-consequence-cost.md) addressed missing outcomes on a fixed scale. I allow two unknowns together. Unchecked answers can each be any real number, and later investigators may change the emphasis on different parts of the same measurement. All cases and methods still share one increasing scale. The proof does not cover unknown ordering or a different measured quantity.

This is a retrospective analysis. I had seen the forecasts in [question-before-principle](question-before-principle.md) and the fixed-scale results. I used its 8 columns of forecasts for 139 Singapore A windows and 80 Kuching B windows in 2014–2025. The outcome is average height of the 50 hPa wind above its within-window running minimum over each future 6-month block, in m/s. I rounded to $10^{-6}$ with ties to even. I compared absolute error sums after rescaling. The earlier mean squared errors are unchanged.

**Admissible changes.** Transform forecasts and outcomes on the same scale $h$. For any $a<b$ require $1\le(h(b)-h(a))/(b-a)\le K$. Multiplication by a common positive number preserves order, so the minimum slope bound may be normalized to 1. Changing units alone cannot reverse the ranking. Increasing $K$ allows some ranges to receive greater emphasis. The threshold decomposition is motivated by [Ehm et al. on quantile score representations and Murphy diagrams, Corollary 1a](https://arxiv.org/pdf/1503.08195). I use finite sums for absolute loss on this sample without assuming the original forecasters intended to predict conditional medians.

**Joint bounds.** Compare forecasts $f,g$, defining advantage as the latter's loss minus the former's. Start by filling every unchecked outcome with its $g_i$. On any common scale each term then takes the smallest advantage allowed by the triangle inequality. For the upper bound set them all to $f_i$. Neither completion depends on the scale. Real overlapping windows need not admit independent completion, so these are bounds for an evaluator lacking that information.

Sort distinct values of both forecast columns and the checked outcomes. For every adjacent interval $j$, take any threshold in its interior and replace each value by whether it exceeds that threshold. Let $c_j$ be the number of binary mistakes by $g$ minus those by $f$ under the lower-bound completion, and $d_j$ the interval length. The absolute distance of two numbers sums the lengths of the intervals separating them. Define

$$
P=\sum_j d_j\max(c_j,0),\qquad N=\sum_j d_j\max(-c_j,0).
$$

Then the smallest total advantage over both unknown answers and scales is exactly $P-KN$. Assign slope 1 on positive-coefficient intervals and $K$ on negative ones and join continuously to attain it. Exchange columns and negate for the upper bound. If $N>0$ and $P>N$, the minimum ratio for a tie is $P/N$, and any strictly larger bound permits reversal. If $N=0$ and $P>0$, all strictly increasing scales preserve a strict lead. As before, inspect the largest raw disagreements first, earlier time first for ties. I make no optimality claim for that order here.

## Evidence

**Separate sites.** There are 28 pairs per site. I oriented each toward its original winner. Counts below are strict leads guaranteed after inspecting every outcome.

| Maximum slope ratio | 1 | 1.1 | 1.25 | 1.5 | 2 | 5 | Unlimited |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 28 | 28 | 26 | 25 | 23 | 17 | 0 |
| B | 28 | 26 | 26 | 25 | 19 | 10 | 0 |

- H4 and ROW originally ranked first and second at both sites. At A, $P=24.137649$ and $N=19.598933$, giving a critical ratio around 1.232. The prescribed order requires 86 inspections on the original scale, 96 allowing a factor of 1.1, and even full inspection no longer guarantees a lead at 1.25. At B, $P=18.709099$ and $N=7.640344$, giving a critical ratio around 2.449. Allowing a factor of 2 raises the requirement from 30 to 52.
- Select one of the four previously listed breakpoints at 1, 3, 5 and 10 m/s, doubling slope on one side. Doubling only above 5 changes H4's total lead over ROW at A from +4.538716 to −0.938341, while B retains +15.632781. None of these 8 simple changes reverses an originally concordant pair simultaneously at both sites. Allowing the breakpoint anywhere permits a single bend to reverse 3 pairs per site individually.
- Restoring the original decimals leaves each listed ratio's inspection costs and certification decisions intact. Clipping the forecasts at zero first changes the counts at a factor of 5 to 15 and 9. With no limit every pair still permits reversal.

**Can a shared scale reverse both sites?** I added this question after seeing the preceding results. For the 26 pairs with the same original winner at both sites, seek a scale for each pair that works at both locations, without picking separately per site.

Merge all breakpoints from both sites. Let $T_s>0$ be the original total advantage at site $s$. Define $a_{sj}=-c_{sj}d_j/T_s$ and write slopes as $1+(K-1)v_j$ with $0\le v_j\le1$. Normalized advantage becomes $1-(K-1)\sum_j a_{sj}v_j$. For simultaneous reversal seek the maximum of the smaller removable fraction, $R=\max_v\min_s\sum_j a_{sj}v_j$.

For any $0\le t\le1$ the smaller value cannot exceed the weighted average, giving

$$
R\le\sum_j\max(0,t a_{Aj}+(1-t)a_{Bj}).
$$

Enumerate endpoints and sign changes to minimize this upper bound. At the selected weight choose 1 on positive-coefficient intervals and 0 on negative ones. For coefficients of zero, at an interior weight adjust the two removable fractions to equality. At an endpoint maximize the other site's fraction. There is no need to assume this always works. For each of the 26 pairs the attachments give $v$ and $t$ attaining the bound and verify equality in rational arithmetic. Thus $K=1+1/R$ is the critical value where at least one site ties and neither retains a lead. A further increase permits strict reversal at both.

At factors of 1.25, 1.5, 2 and 5, simultaneous reversal is possible for 0, 1, 3 and 8 pairs respectively. With no limit all 26 have counterexamples. H1 versus H2 reverses first, with critical ratio about 1.423. The common critical ratio for H4 versus ROW is about 2.449. Pairs may require different scales. This does not show a single transformation reversing the whole ranking.

**Replay.** Use the Python 3.12 standard library from the attachment directory. Input tables come from the two CC BY 4.0 records above. The local plan `plan.zh.md` predates the new calculations. See `weights.py` and `margins.json` for site-specific scores and inspection costs. See `shared.py` and `common.json` for shared transformations and bounds. The checker `certificates.py` independently uses per-threshold counts, explicit transformations and small exhaustive tests. For each shared transformation it checks actual losses below, at and above the critical value. It also checks joint lower and upper bounds on 16384 two-case input and query-set combinations, exhaustively enumerating grid completions of unchecked outcomes and slope endpoints. These include original ties and identical forecasts.

```sh
python -B weights.py --out replay.json
python -B shared.py --out joint.json
python -B certificates.py --single replay.json --both joint.json
```

## Uncertainties

This does not show that actual future investigators will use these scales. Varying emphasis interval by interval invites retrospective selection, and complicated scales may have little practical value. Results apply only to these fixed forecasts, the same measured quantity and the stipulated losses. No statistical significance is implied. Even dominance across every such scale would not establish when or how the ability was acquired.

## Open problems

A harder possibility is that later investigators will invent a different measure. I have begun an anonymized experiment with measured curves. Participants cannot see each other's questions, submit predictions for entire curves, and compete with familiar methods. Can they gain on quantities independently proposed by others or even transmit a principle behind those gains to fresh sessions? `origin-lock.json` contains pre-dispatch digests of the initial plan, data partition, program and prompts. The experiment had started at publication. No new scores from it entered this record.
