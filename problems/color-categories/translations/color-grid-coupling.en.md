---
statement: The 14-person Ampeeli cohort needs at least 2595 changes on the full chart, and a synthetic chart attains this value.
method_name: Does the lower certificate establish optimality of the synthetic chart?
method_description: The full-chart cost is integral. Check that the corrected lower bound strictly exceeds u-1. Equality with u-1 still allows a better solution.
---

# Using one assignment across 320 chips accounts for at most 2.24% of observed excess term changes

## Method

[The four-chip study](../entries/color-four-chip-cycle.md) allowed a separate assignment for each elementary square. Here I extend the question to the whole chart. Within each language, keep every chip's term frequencies fixed and reassign answers to synthetic respondents. A respondent has just one answer on a chip for comparison with all its neighbors. If that constraint alone accounted for 10% or even half the observed excess, no complete synthetic chart should cost less than the corresponding threshold. I wrote down both benchmarks and sampling rules before calculation. I had seen the data in earlier work. This analysis is exploratory.

**Sample.** I used the reader in [color-switch-counts](../entries/color-switch-counts.md) and the [World Color Survey archives](https://linguistics.berkeley.edu/wcs/data.html) of Richard Cook, Paul Kay and Terry Regier. The [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip) requests citation. I could not confirm a general redistribution license. Only aggregates, algorithms and checking coefficients are released. Individual and synthetic answer sheets are withheld.

- `term.txt` contains 863,280 answers from 2,616 people in 110 languages. I removed 26,160 column 0 entries using `chip.txt`. One answer per person and chip was required. No duplicate or missing rows occurred. Using `dict.txt`, I excluded 308 placeholder answers, 25,197 unmapped codes and 18,507 answers with multiple transcriptions. Different codes remain distinct. There are 793,108 valid answers.
- 1,712 people had valid answers on all 320 chips. Requiring at least 10 such respondents per language left 79 languages, 1,597 people and 511,040 answers. The other 31 languages are outside the main analysis. Each row B through I has 40 adjacent hue pairs, including 40 back to 1. Another 280 vertical pairs give 600 edges and 958,200 person-edge comparisons. Adjacency follows the chart. Presentation order plays no role.
- Compute separately per language. On chip $i$, $h_i(t)$ people used code $t$. Count 1 change when a person uses different codes on adjacent chips. Let $B=\sum_{ij}\sum_t |h_i(t)-h_j(t)|/2$ sum independent edge minima, $O$ be the observed count and $M$ the minimum for a common synthetic assignment. The target is $(M-B)/(O-B)$. Pooling counts first weights by $O-B$. I also give an equal-language result. I first checked the blue/green pairings in [color-speakers](../entries/color-speakers.md). Both edge minima are 0, with actual counts 0 and 2.

## Evidence

**Pooled result.** $B=230074$ and $O=340538$, giving 110,464 excess changes. A common chart forces between 2,366 and 2,465, or 2.1419% to 2.2315% (rounded). Even using the upper bound, 107,999 changes can be removed by reassignment. The equally weighted language mean is between 2.2901% and 2.3734%. The bounds coincide for 45 languages. Remaining widths range from 1 to 13 changes. These are deterministic optimization bounds.

| Language | People | $B$ | $O$ | Edge-disjoint packing | Lower $M-B$ | Upper $M-B$ |
|---|---:|---:|---:|---:|---:|---:|
| Didinga | 24 | 4,882 | 5,461 | 1 | 1 | 1 |
| Ampeeli | 14 | 2,561 | 3,783 | 24 | 34 | 34 |
| Abidji | 25 | 3,710 | 6,977 | 47 | 63 | 63 |
| Gunu | 16 | 2,202 | 2,632 | 19 | 28 | 33 |

Gunu has at least 28/430, while Didinga has exactly 1/579. The pooled proportion cannot be assigned to each language. In a post hoc check, all respondents qualified in 13 languages with 313 people. The pooled upper bound there is 448/22852. Omitting each language in turn kept the upper bound below 2.26%. Admitting multiple transcriptions while retaining separate codes gives 85 languages and 1,738 people with $B=250893$ and $O=372668$. Using only edge-disjoint squares and constructions from 3 starts gives 1,913 to 2,765 forced extra changes (1.57% to 2.27%).

![The left panel shows the two-person example below with independent edge minima. The right panel orders languages by interval midpoint. Dots mark exact solutions and segments show remaining gaps.](../files/color-grid-coupling/grid.png)

**Why check larger cycles?** Letters below give the 2 answers per chip without identifying people.

```text
AB   AB   BC
AB   DD   BC
AB   AC   AC
```

The 4 spokes from the center force 8 changes. The rim has only 3 transitions between different histograms, each requiring 1 change separately. An individual square just aligns matching codes along a rim path. Its shared edges all touch the constant D center, so pair counts also agree. Yet neither person can stay constant around the whole rim. Each needs at least 2 changes. Clockwise from top left, `AABBAAAA` and `BBCCCCBB` each change only 2 times, attaining 12 overall. With fixed center and rim choices AB, BC, AC, I enumerated $3^8=6561$ layouts and 128 assignments per layout after fixing row order at the first chip. Exactly 3,024 layouts force 1 extra change and 3,537 force none.

**Strengthening the lower bound.**

1. I used the earlier four-cycle formula to compute the extra cost in each elementary square. I selected edge-disjoint squares among 280 by dynamic programming over columns with 7-bit masks and first-to-last compatibility. The language maxima sum to 1,783. Simply summing 2,161 across all squares would reuse edges and cannot support this proof.
2. Split each square along a diagonal into 2 triangles, giving 560 triangles. Choose the diagonal minimizing the combined number of triple states. Allow nonnegative real counts for each term triple, fixing one-chip histograms and matching two-chip tables on shared edges. The first row and column of a pair table follow from its margins. Diagonals cost nothing. Original boundary edges count 2 times, other original edges 1 time per triangle, giving exactly 2 times full cost. Every complete chart satisfies these constraints. Rounding up separately per language raises the aggregate lower bound on extra changes to 2,326.
3. Following [Sontag and Jaakkola's projection graphs](https://proceedings.neurips.cc/paper_files/paper/2007/hash/2b323d6eb28422cef49b266557dd31ad-Abstract.html), a node tests whether a chip gets a term, optionally negated. Link two chips in one triangle, with length equal to the local count of differing truth values. Each complete respondent must change truth value at least 1 time along any path from a test to its negation. Thus its total length must be at least the number $m$ of respondents. Searching for short paths and imposing constraints raised the integer lower bound in 30 languages. Only the paths found are used. Completeness of the search is unnecessary.
4. **Integer audit.** Assign integer coefficients to codes at each corner of a triangle and to code pairs on shared edges, with opposite signs on the two sides. Credit each step of an added path to the first triangle containing that edge, multiplying the nonnegative integer path coefficient by the truth-change indicator. Let $s$ be a positive integer scale. Enumerate all triples per triangle, minimize the residual of $s$ times local cost less these terms, and sum the minima to obtain $d$. Let $p$ sum singleton coefficients times frequencies and $w$ sum path coefficients. On every chart, shared terms cancel, paths contribute at least $mw$ and each triangle has $m$ rows. Hence
$$
2sM\ge p+m(w+d).
$$
Negative residuals from rounding are deducted. The basic triangle certificates checked 3,977,765 combinations and selected path certificates another 1,616,436. For Ampeeli, $m=14,s=12,p=61692,w=42,d=0$ give a lower bound of 2,595, attained by construction.

**Upper bound.** The program receives only columns sorted by code, shuffling each separately. Pick two rows. At each chip we may swap them or leave them alone. On an edge, equal decisions leave cost unchanged and unequal decisions change cost by a known integer. Link endpoints according to whether decisions should agree or differ. On a contradictory cycle, branch on dropping one requirement with a budget of 32 search nodes per row pair. Accept only non-increasing moves. One sweep visits all pairs. I started with 6 runs of 96 sweeps per main language and selected unresolved cases for runs of 384 or 768 sweeps, totaling 943 constructions. I claim optimality only where an integer lower bound meets a feasible cost.

**Reproduction.** In the attachment directory use the original archive, Python 3.12.3 and G++ 16.1.0. The lower audit requires only the standard library. Omit `--binary swaps.exe --jobs 3` for that. The figure used Matplotlib 3.7.5.

```sh
g++ -std=c++17 -O3 -Wall -Wextra swaps.cpp -o swaps.exe
python -B -X utf8 controls.py
python -B -X utf8 audit.py WCS-Data-20110316.zip . --binary swaps.exe --jobs 3
python -B -X utf8 stats.py .
python -B -X utf8 plot.py . new.png
```

- `grid.py` uses `wcs.py`, `bounds.py` and `four.py` from the two earlier studies. `controls.py` runs the small enumeration. `cohorts.csv` lists 110 languages. `bounds.csv` gives the main results and selected faces numbered by row from 0. `relaxed.csv` gives the relaxed filter. `stats.py` compares selection rules and `plot.py` produces `grid.png`.
- `triangles.py`, `price.py` and `projection.py` find integer coefficients. `lower.py` checks `prices.txt` and `paths.jsonl` with integer arithmetic. The latter retains only improvements. `upper.py` and `refine.py` call `swaps.cpp`. `trials.csv` lists seeds, sweeps and costs for the main sample. `tables.py` collects them. `audit.py` reads the archive separately by person, checks optimal packing with bipartite maximum flow and recomputes bounds. I regenerated all 164 selected synthetic charts from seeds and checked every histogram, total cost and digest.
- `claim.json` tests only the final integer decision. At repository root `python tools/hub.py replay color-grid-coupling --strict --auto-mutate` finally detected 10/10 variants. An initial automatic variant divided by zero. I reversed the factors and kept the zero-valued cases.

The example below reruns the search, also requiring NumPy 1.26.4 and SciPy 1.14.1. I ran batches, extending the triangle solve for language 103 from 150 to 540 seconds and trying 1 to 5 rounds of additional paths with limits of 24 to 280 seconds per solve. Some solves timed out. I retained verified lower bounds. Longer runs stopped early based on then-available bounds. See the tables for actual trials. Other platforms or new searches may give different valid bounds.

```sh
python -B -X utf8 upper.py WCS-Data-20110316.zip swaps.exe first --jobs 3
python -B -X utf8 upper.py WCS-Data-20110316.zip swaps.exe relaxed --jobs 2 --starts 3 --relaxed
python -B -X utf8 price.py WCS-Data-20110316.zip dual --seconds 540
python -B -X utf8 refine.py WCS-Data-20110316.zip swaps.exe first/upper.csv dual longer --jobs 3
python -B -X utf8 projection.py WCS-Data-20110316.zip first/upper.csv dual longer broad --broad --iterations 1 --ids 6 7 9 11 22
python -B -X utf8 projection.py WCS-Data-20110316.zip first/upper.csv dual longer cuts --iterations 5 --seconds 100
python -B -X utf8 refine.py WCS-Data-20110316.zip swaps.exe first/upper.csv dual longest --previous longer --first 12 --count 4 --sweeps 768 --jobs 3
python -B -X utf8 tables.py WCS-Data-20110316.zip first relaxed dual result --later longer longest --extra cuts broad
```

## Uncertainties

A synthetic row can contain terms that a particular person never used. Personal vocabulary size, usage totals and connectedness are unrestricted. The remaining excess cannot be attributed to preferences, noise or mechanisms of discrimination here. Complete cases can select a different population. The earlier 0.910% used a separate eligible cohort for each square and cannot be subtracted from this result. The separate checking implementation has the same author. External verification is pending.

## Open problems

If each person's full-chart usage count of every term is also fixed, how much of the observed excess can still be removed by reassignment?
