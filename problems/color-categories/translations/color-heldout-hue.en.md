---
statement: Uniformly and independently sampling 5 responses without replacement from each of Chinese bins 8 and 9 gives mean total variation distance 4048121289/4813289152.
method_name: Mean total variation after equalizing to 5 responses per bin
method_description: For each pair of subsets the total variation equals 1 minus the overlap divided by 5. Average across the z pairs.
---

# The mean distance at three edges chosen using Chinese and Korean exceeds the ring mean in 16 further languages

## Method

Following [color-boundaries](../entries/color-boundaries.md), first mask each of Chinese, English and Korean in turn. Then separate selection from testing, **fixing Chinese and Korean as the only donors and excluding English from the main test**. This removes prediction of other Indo-European languages by a relative, English. The aim is to find positions with large average changes. I also check recovery of the top three.

**Source.** I used the [updated aggregate table](https://github.com/uwdata/color-naming-in-different-languages/blob/b107a8c599019426244711f46cf424339091708b/model/binned_hue_colors/hue_color_names_binned_36_aggregated.json) from Younghoon Kim, Kyle Thayer, Gabriella Silva Gorsky and Jeffrey Heer's [Color Names Across Languages](https://idl.uw.edu/papers/multi-lingual-color-names) project. Derived statistics follow its [CC BY 4.0 license](https://github.com/uwdata/color-naming-in-different-languages/blob/b107a8c599019426244711f46cf424339091708b/LICENSE). Read `colorNameBinCounts` by `terms`, retaining the source's processing without merging similar spellings or translating words. All 2,582 nonzero cells from `hue-counts.csv` in [color-categories](../entries/color-categories.md) matched.

The 29 languages have 80,255 responses. Participant numbers cannot be inferred from these aggregates. Examples from the three exercise languages were visible earlier. After inspecting structure, some terms and bin counts, I recorded these rules before computing predictions or test distances. Repeated sampling and a same-term control were added post hoc. The plan was local, without external preregistration.

1. Edge $j$ starts at bin $j$ and ends at the next bin, from 0 through 35 with 35 returning to 0. Compute $D=\sum_t|p_j(t)-p_{j+1}(t)|/2$ within a language. Do not fill missing bins with zero. Require at least 5 responses per bin. Thai bin 28 was empty. Another 9 languages had nonempty bins below threshold. See `coverage.csv`.
2. Compute distances by position within each donor language, then average equally across donors. Choose the largest 3, splitting remaining slots equally across cutoff ties. No actual cutoff tied. Normalize weights and fix them. Lift is the target's weighted chosen mean less its ring mean. Read position $(j+s)\bmod36$ for target shifts $s=0,\ldots,35$. Include ties in comparisons.
3. For common counts use $E_5$ in the main test, the expected $D$ for independent samples of 5 existing responses without replacement within each neighboring bin. For bin totals $n,m$ and subsample counts $X_t,Y_t$ of term $t$,
$$
E_k=1-\frac{1}{k}\sum_t\sum_{r=1}^k\Pr(X_t\ge r)\Pr(Y_t\ge r).
$$
Overlap sums the lesser count of each term. With $a$ copies in $n$ items, there are $\binom ai\binom{n-a}{k-i}$ subsets with exactly $i$ copies. Use rational arithmetic. On `zh` edge 8, drawing 5 from each of 38 and 32 responses gives a mean distance near 0.84103 over 101,079,072,192 subset pairs. This quantity retains small-sample effects.
4. Chinese and Korean supply 4,124 responses. The 16 further languages supply 18,224. Referring to [WALS Online](https://wals.info/) edited by Dryer and Haspelmath and [CLDF v2020.4](https://doi.org/10.5281/zenodo.13950591) (CC BY 4.0), I grouped 11 Indo-European and 2 Uralic targets, with Arabic, Turkish and Vietnamese each separate. These are comparison blocks only. Representative entries map broad language labels without inferring respondents' dialects or ancestry.
5. Give languages equal weight within each of 5 equally weighted blocks. Rotate whole rings together within blocks and separately across blocks, enumerating $36^5$ combinations. A nonpositive lift or a score outside the inclusive upper 5% would fail to support the proposed alignment. I also rotate all blocks in unison over only 36 offsets to check sensitivity to independent block rotations.

## Evidence

**Original exercise.** The table uses raw $D$ and only the other two languages as donors. All three observed alignments strictly beat all 35 shifts. Weakest means the lowest actual selected distance and missed the highest unselected one.

| Masked | Predicted edges | Ring | Chosen | Lift | Weakest | Missed |
|---|---|---:|---:|---:|---|---|
| Chinese | 0, 8, 25 | 0.3660 | 0.6862 | 0.3202 | 25 | 34 |
| English | 0, 8, 25 | 0.3048 | 0.6196 | 0.3148 | 25 | 35 |
| Korean | 0, 8, 34 | 0.3563 | 0.6605 | 0.3041 | 34 | 25 |

**Held-out test.** Chinese and Korean $E_5$ select 8, 12 and 34. Lift is positive in all 16 targets. With equal blocks the ring mean is 0.41531, the selected mean 0.66875 and lift 0.25344. Equal-language lift is 0.25414. Every block peaks uniquely at the original alignment. Thus only 1/60,466,176 independent block rotations reach the observed score, versus 1/36 synchronous rotations. These are exact ranks under two rotation schemes. They do not give population significance probabilities.

- The targets' block-weighted top five are 8, 0, 13, 34 and 12 in order. All predictions are in the top five, but only 1 is in the actual top three. Persian edge 12 at 0.37696 even falls below its ring mean of 0.41198. Danish, Spanish and Russian each have 1 better shift, all $s=32$, equivalent to choosing 4, 8 and 30.
- Without equalizing counts the donors select 0, 8 and 25, exactly the top three block-weighted raw distances in the targets, with lift 0.32638. Adding English as a donor under $E_5$ does not change the three. With $E_{10}$ only 6 Indo-European targets remain. Predictions are 0, 8 and 34 with lift 0.27644.
- Remove the strongest donor edge 8, keeping 12 and 34. Lift stays positive in all 16 languages, with block mean 0.17772. But 2/36 synchronous rotations match or beat the original and 15 languages individually have a better shift. A post hoc target score averages within-bin agreement for two distinct records across the two bins and subtracts agreement between one draw from each bin. With the original predictions, lift is 0.12962. Magnitudes across scoring rules are not directly comparable.

![Dark line gives donor expected distances, green the target block mean and thin lines individual targets. The ribbon shows colorSet representatives of starting bins. Bars show reselected top-three inclusion.](../files/color-heldout-hue/transfer.png)

**Ranking expectations differs from ranking actual draws.** I repeatedly drew 5 responses per donor bin, using the same bin sample for both incident edges. Cutoff ties receive expected weights under uniform tie breaking. With PCG64 seeds 812 and 2026 and 50,000 repetitions each, the mean overlap with the fixed three was 1.405 and 1.403 edges. Exact-set recovery was 4.72% and 4.66% (Monte Carlo standard errors near 0.073 percentage points each). Using exact target $E_5$ still gave mean lifts of 0.18284 and 0.18286. Average predictive value survives changes in the exact locations.

**Reproduction.** In the attachment directory use Python 3.12.3. The first two steps need only the standard library, the others use NumPy 1.26.4 and Matplotlib 3.7.5. Use the linked original file and a new `out` directory.

```sh
python -B -X utf8 predict.py hue_color_names_binned_36_aggregated.json out
python -B -X utf8 audit.py hue_color_names_binned_36_aggregated.json out
python -B -X utf8 sampling.py hue_color_names_binned_36_aggregated.json out
python -B -X utf8 plot.py hue_color_names_binned_36_aggregated.json out new.png
```

- `distances.py` checks version, vocabulary and counts. `predict.py` outputs `coverage.csv`, individual `edges.csv`, predictions and failures in `forecasts.csv`, all rotations in `shifts.csv`, block results in `blocks.csv` and `summary.csv`. Divide blocks in half and sort to count combinations meeting the threshold.
- `audit.py` recomputes 684 positions by absolute subset count differences, checks 3,420 rotation scores and recounts by recursive losses from each block maximum. Results agreed. It also directly enumerates 14 small examples. Constant distances gave no alignment advantage. Artificial aligned and shifted controls gave opposite signs. `sampling.py` generates `sampling.csv` and `plot.py` draws `transfer.png`.
- `claim.json` only tests the step from total overlap to mean distance. At repository root `python tools/hub.py replay color-heldout-hue --strict --auto-mutate` detected 6/6 variants.

## Uncertainties

Shared platform, stimulus spacing, devices, display conditions, vocabulary truncation and cultural contact can all create common patterns. Cyclic shifts also change stimulus alignment and cannot exclude these factors. A block may contain just one language. Responses do not count independent people. Sampling does not reconstruct within-person pairs. Monte Carlo standard errors do not measure population uncertainty. Results concern naming frequencies in this table and cannot establish personal visual discrimination.

## Open problems

On independent physical chips, how much predictive information do other languages' boundaries add after controlling visual distance, lightness and chroma?
