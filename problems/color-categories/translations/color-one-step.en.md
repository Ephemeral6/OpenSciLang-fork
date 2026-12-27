---
statement: Pooling 79 languages with personal term totals and chip frequencies fixed, restricting each term to the one-step neighborhood of its original use permits removal of at least half the excess. Matching individual occurrences within one step makes half impossible.
method_name: Can the two rules certify removal of half and impossibility of half respectively?
method_description: Compare the achieved count for the broader rule and the lower bound for the stricter rule with the midpoint between the observed and independent-edge counts. Equality suffices for the first test and the second requires strict excess.
---

# Can moving color terms one step remove half the excess changes? It depends on matching individual occurrences

## Method

[The previous study](../entries/color-personal-totals.md) fixed both each chip's term counts and each person's full-chart usage of each term. Both totals still permit long moves. Keeping both fixed, I distinguished two one-step rules before calculation and asked if half the excess over independent edge minima could be removed.

- **S, local support.** Every new code must be one that the same person originally used on that chip or one immediately above, below, left or right. Always check the original chart so repeated moves cannot extend the range.
- **M, one-to-one matching.** Also send each original answer of this person to a distinct destination, possibly its original position. Every destination must receive exactly one answer of the right code. Each move takes at most one step. Every M chart satisfies S.

**Sample.** I used the [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) by Richard Cook, Paul Kay and Terry Regier, [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip). Citation is requested. A general redistribution license was not confirmed. Only aggregates and algorithms are released, withholding personal IDs, responses and individual coefficients. I used the [color-switch-counts](../entries/color-switch-counts.md) and [color-grid-coupling](../entries/color-grid-coupling.md) filters. I had seen the data. This is exploratory.

`term.txt` contains 863,280 entries from 2,616 people in 110 languages. Remove column 0 using `chip.txt` and exclude placeholders, unmapped codes and multiple transcriptions using `dict.txt`. Keep codes distinct and require one row per person and chip. No duplicate or missing rows occurred. Of 793,108 valid responses, keep people with all 320 chips valid and at least 10 such people per language, giving 79 languages, 1,597 people and 511,040 responses. Rows B to I with hue columns 1 through 40 wrapped and adjacent rows give 600 edges. Steps refer to the chart. Equal visual distances are not assumed.

**Quantity.** Count 1 when a person uses different codes on an edge. I first checked both [color-speakers](../entries/color-speakers.md) blue/green examples. Edge minima are 0, observed counts 0 or 2. Within each language let $B$ sum half the absolute frequency differences on each edge, $O$ be the observed count and $C$ the minimum under a specified rule. If $L\le C\le U$, the maximum removable fraction lies in
$$
[(O-U)/(O-B),\ (O-L)/(O-B)].
$$
Pool counts before division, also reporting equal-language means. A construction with $2U\le O+B$ proves half possible. Proving impossibility requires $2L>O+B$. An admissible M chart reaching half, or an S witness violating a constraint, would refute the corresponding evidence.

## Evidence

**The bounds separate.** Pooled $B=230074$ and $O=340538$ leave 110,464 excess changes. Half corresponds to 285,306 changes. An S chart removes 62,150. M can remove at most 53,373. The last 3 columns classify individual languages by whether half is attainable.

| Rule | $L$ | $U$ | Maximum removable fraction | Yes | No | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| S | 258,528 | 278,388 | 56.26%–74.24% | 56 | 3 | 20 |
| M | 287,165 | 313,125 | 24.82%–48.32% | 3 | 42 | 34 |

![The left example has local support without a matching. The right shows deterministic pooled bounds with a dashed line at half.](../files/color-one-step/locality.png)

**A hand check.** On 6 consecutive chips change `AABABB` to `ABBAAB`. A second person makes the corresponding change with A and B interchanged. Use C elsewhere. Both totals hold and both satisfy S. But new positions 4 and 5 of the first person both need the original A at position 4. No matching exists. A separate maximum matching program found that 1,591 of the 1,597 rows in the selected S charts violated M, leaving 28,586 original answers unmatched in total. The selected M charts left 0 unmatched.

**Counterexamples and sensitivity.** Even S removes at most 175/430 for Gunu, 332/818 for Shipibo and 572/1225 for Walpiri. Conversely Wobe, Ejagam and Múra Pirahã have M constructions removing at least half. Equal-language mean bounds are 56.77%–73.89% for S and 26.40%–49.10% for M. Omitting each language in turn gave a minimum S construction fraction of 55.72% and a maximum M ceiling of 48.71%. Keeping separate codes but allowing multiple transcriptions changed only 8 eligible cohorts. Across 85 languages with 1,738 people, S removes 56.13% and M at most 48.42%.

**Constructing $U$.** I adapted the earlier [minimum cost circulation](https://courses.csail.mit.edu/6.854/21/Notes/n10-mincostflow.html) exchanges. Each round scans adjacent chip pairs, a random 320 pairs at distances 2 or 3, then all respondent pairs on each checkerboard color. The chip pair distance only proposes a swap. Every target code must still pass the original neighborhood check. M also repairs the original-to-new matching by augmenting paths, discarding proposals if repair fails. Start at observed responses sorted by answer sequence. For language number $i$, use seeds $100i+j$ for $j=0,1,2,3$, running 160 rounds each and taking the lowest cost in that language. The same $j$ across all languages already removes 60,944 to 61,150 changes under S. With 2 seeds and 100 rounds, S removed 61,361 allowing both axes, 43,096 allowing hue only and 37,978 allowing lightness only. These constructions do not order the single-axis optima.

**Proving $L$.** Changes equal person-edge comparisons less agreements. Bound agreements from above, within languages.

1. A decision fills a person's destination chip from one allowed source. An S source is a term with quota equal to this person's original count. An M source is one original response with quota 1. Each decision also consumes one unit of the person-destination quota and the chip-term quota.
2. For each person, edge and potential common term, let $y$ indicate its use at both ends. It cannot exceed the indicator for that term at either endpoint. Under M, for an original token available at both ends, at least one endpoint must use a different token. Thus $y$ is also bounded by the sum of indicators of other sources at the ends. If both have only the same token, agreement is impossible.
3. **Shared center.** Under M fix a center, a term and a subset of neighbors. If the center uses original token $a$ for the term, tokens for agreeing neighbors must come from the union $T$ of their allowed sources excluding $a$. Thus the sum of the edge indicators $y$ is at most the sum over center decisions for that term of the decision indicator times $\min(k, |T\setminus\{a\}|)$, where $k$ counts neighbors. The initial integer lower bound without these inequalities was 283,560. Searching again with them gave 287,165. The search budgets also differed.
4. Give these inequalities nonnegative integer multipliers so the total coefficient of each $y$ on the left is at least $D=10^6$. For every decision, the integer prices of its source, chip-term and person-chip quotas must sum to at least its total right-hand coefficient. Round the first two price types, then set the last to the maximum uncovered amount among decisions for this person and chip. Exact quotas allow negative prices. Adding the inequalities, let $P$ sum prices times quotas and let $m$ be the number of people. Then $L=600m-\lfloor P/D\rfloor$. Round separately per language.

The multiplier search draws on [Pock and Chambolle](https://mlanthology.org/iccv/2011/pock2011iccv-diagonal/) for diagonal preconditioning and [first-order linear programming](https://arxiv.org/abs/2106.04756). Some full linear program trials timed out. A projection iteration stalled and was changed to stop when the active set stops shrinking. Only final integer inequalities are needed, without a convergence assumption. A separate implementation reconstructed coefficients by term and original position, checking 3,107,918 decisions and 2,480,326 agreement indicators. Both implementations have the same author. External verification is pending.

**Reproduction.** In the attachment directory use Python 3.12.3, G++ 16.1.0, NumPy 1.26.4, Numba 0.61.2, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
g++ -std=c++17 -O3 -Wall -Wextra move.cpp -o move.exe
python -B -X utf8 controls.py move.exe
python -B -X utf8 recheck.py WCS-Data-20110316.zip move.exe bounds.csv --jobs 2
python -B -X utf8 certify.py WCS-Data-20110316.zip bounds.csv
python -B -X utf8 tables.py .
python -B -X utf8 sensitivity.py .
python -B -X utf8 plot.py . new.png
```

- `move.cpp` and `localstudy.py` generate constructions, using the earlier `quota.py`. `trials.csv` gives the main runs and `axes.csv` the axis controls. The 1 after S or M is the radius. B, H and V denote both, hue and lightness. `recheck.py` uses the earlier `audit.py` to reread the archive, regenerate 158 charts and redo matching.
- `limits.py` builds constraints. `dual.py` and `stars.py` search for multipliers. `certify.py` recomputes selected bounds in `bounds.csv`. `tables.py` summarizes, `sensitivity.py` reads changed cohorts under the relaxed filter in `revised.csv`, and `plot.py` redraws `locality.png`. Personal coefficients are regenerated locally. Different prices found under different floating point environments should be checked separately.
- `controls.py` exhaustively enumerates assignments for 672 small charts. None of 2,016 checks exceeded the corresponding optimum. Both radius 0 controls preserved the original chart. `claim.json` tests only the half threshold. At repository root `python tools/hub.py replay color-one-step --strict --auto-mutate` detected 9/9 variants.

To search again use the commands below. Some calculations were run in batches by language number.

```sh
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe near.csv --rounds 160 --starts 4
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe direction.csv --rounds 100 --starts 2 --rules S1H S1V M1H M1V
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe axisbase.csv --rounds 100 --starts 2
python -B -X utf8 dual.py WCS-Data-20110316.zip allbound.csv --epochs 7 --steps 180
python -B -X utf8 stars.py WCS-Data-20110316.zip strong.csv --epochs 7 --steps 400
```

## Uncertainties

The intervals are optimization bounds without sampling confidence levels. Reassignment changes recorded response patterns. It does not show that people misperceived colors by one step. Selection of complete responses, transcription and chart geometry matter. M constructions are still far from the ceiling. The exact achievable fraction is unknown.

## Open problems

If steps are replaced by distances in a measured color space and the number of eligible neighbors matched across lightness and hue, do the rules still fall on opposite sides of half?
