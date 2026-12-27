---
statement: For chips adjacent to personal foci, selecting one word per language by participant count misses the planned one-sided bound criterion. An exploratory analysis using all qualifying words and jointly permuting profiles within identical word memberships meets it after centering.
method_name: One-sided bound for the centered gap
method_description: Check that g is positive and its square strictly exceeds 19 times the variance sum v.
---

# Near a best example, its chooser uses the word 1.12 percentage points more often than peers

## Method

When a person points to the best example of a word, do they use it more than peers on nearby colors? I compared them on **the very same positions** with other speakers of their language who also provided examples of that word. First, the blue and green controls from [color-speakers](../entries/color-speakers.md) both give $D=0$, with 0 and 2 actual switchers respectively. Here I linked responses from two tasks directly. I had used the naming data before and inspected focus formats and examples. I wrote down the main analysis, falsification rule and sensitivity checks before linking, without public preregistration. I added joint permutations, the same-people comparison of two words and simulation after seeing results.

**Responses.** I used Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 release](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip). Following [color-switch-counts](../entries/color-switch-counts.md), I checked `term.txt`, `chip.txt` and `dict.txt` separately in 110 languages. I kept the 320 chromatic chips in rows B–I and columns 1–40, excluding placeholders and codes with missing or multiple transcriptions, without merging synonyms. Among 2,616 people there were no missing or duplicate chip responses, with 793,108 valid answers and 1,712 fully valid charts.

I used language, speaker, response sequence and term code per the [original](https://linguistics.berkeley.edu/wcs/data/readme/foci-readme.html) and [expanded](https://linguistics.berkeley.edu/wcs/data/readme/foci-exp-readme.html) specifications. The 18,172 records had 18,170 distinct four-field keys. A separate parser for ranges and lists reproduced all 110,784 expanded positions after combining identical keys. Of the 2,568 speaker keys with focus reports, 3 had no match in the naming file. I successively excluded all 508 records with repeated reports per person and code, 5,251 including nonchromatic positions, 642 with invalid codes, 4,073 without complete naming charts, 461 with fewer than 5 uses of the code on chromatic chips, and 631 with no eligible neighbors. This left 6,606 reports. Multiple positions in one report form a set.

**Excluding direct hits.** Count the fewest horizontal and vertical steps from a person's focus set to each chip, wrapping hue. Compute distances before removing every chromatic location selected for this code in the language, including reports outside the cohort. Use distance 1 for the primary analysis. Select the code with most eligible people in each language, requiring at least 10 and breaking ties lexicographically. Let $A_{ij}$ be the proportion of person $i$'s neighboring chips named with this word by person $j$, counting each position once. Weight people equally, take self minus the mean for the other eligible speakers, then weight languages equally. With $m$ speakers, let $H$ be $A$ minus row and column means plus the grand mean. Then

$$\Delta=\frac{\operatorname{tr}(A)-\sum_{ij}A_{ij}/m}{m-1},\qquad V=\frac{\sum_{ij}H_{ij}^2}{(m-1)^3}.$$

Fix the participants and both sets of responses and uniformly permute naming charts within each language, independently across languages. After centering, all row and column sums vanish and the diagonal sum has expectation zero. The same-row contribution to its second moment is $\sum H_{ij}^2/m$. Distinct rows cannot take the same column and together add $\sum H_{ij}^2/[m(m-1)]$. Thus the variance of the gap is $V$. Set $g=\sum\Delta$ and $v=\sum V$. Require both $g>0$ and the one-sided Cantelli bound $v/(v+g^2)<0.05$. Missing the criterion does not establish absence of individual differences.

## Evidence

There are 73 languages, 1,374 people, 3,380 person–target combinations and 12,984 distinct unordered within-language pairs of people. **Self 72.95%, peers 71.83%, gap +1.12 percentage points, missing the primary criterion.** There are 45 positive and 28 negative languages. Ngäbere K gives +15.84 and Maring ME gives −19.33 points. Dropping one language at a time leaves the mean positive at +0.92 to +1.41 points with bounds of approximately 0.184 to 0.350.

| Distance | Self % | Peers % | Gap (points) | One-sided bound |
|---|---:|---:|---:|---:|
| Own focus, unmasked | 85.08 | 82.77 | +2.30 | 0.1000 |
| 1 | 72.95 | 71.83 | +1.12 | 0.2628 |
| 2 | 68.31 | 66.04 | +2.27 | 0.0402 |
| 3 | 59.60 | 58.49 | +1.12 | 0.1003 |
| 4 | 50.46 | 49.42 | +1.02 | 0.0885 |

The same people had targets throughout. Gaps computed before rounding do not decrease monotonically with distance. The primary conditional standard deviation was 0.6693 points. With PCG64 seed 73 and 200,000 permutations, the simulated standard deviation was 0.6690. There were 9,206 draws at least as large as observed (tolerance `1e-12`), giving an add-one upper-tail fraction of 0.0460. A simulation estimate below a variance-only upper bound does not justify changing the primary criterion.

- The 300 pairs with identical usage counts span 64 languages. Averaging equally across pairs within language, then across languages, gives +0.81 points. For the 3,177 pairs differing by at most 10% of the larger count the gap is +1.30 points.
- Restricting to single-chip reports with at least 5 people per group gives +1.84 points in 65 languages. Allowing multiple transcriptions per code and reselecting words gives +1.60 points in 79 languages. Rotating the neighboring chips by 10, 20 and 30 hue columns, then masking that code's foci again, gives −1.22, +0.05 and −0.32 points. Comparing only nonempty sets each time, the original positions give larger gaps in each contrast.
- I rescored the same people qualifying for both top-ranked words, requiring at least 10 per language. Among 1,082 people in 62 languages, the first gives +1.06 and the second +2.73 points. Only 32 languages favor the second.

**One naming chart across words.** Giving equal weight to all qualifying words within each language, then to languages, yields 281 language–word combinations with 4,662 memberships among 1,451 people. To preserve dependence across words, jointly permute full charts only among people with exactly the same set of qualifying words. Blocks move independently and singletons stay fixed. The 3,933 memberships of 1,263 people can move. Retain original denominators and all participants. In a language with $T$ words, for each block take the corresponding submatrix of each relevant word, divide it by $T(m_t-1)$ and add them to obtain $B$, where $m_t$ is the original count for the word. For block size $n>1$, the contribution to observed minus expected is $\operatorname{tr}(B)-\sum B_{ij}/n$. Its variance is the sum of squares after double centering divided by $n-1$. Sum over blocks and use the same bound.

The observed gap is +3.15 points, the restricted reference mean +1.23 and the centered gap **+1.93**, with 54 languages positive, 19 negative and a bound of 0.04435. Dropping Ngäbere raises it to 0.05023, the only 1-language deletion that crosses the threshold. With identical blocks but counting only the first word, the centered gap is +0.42 points with a bound of 0.67471. This comparison is exploratory.

![Self versus peers, variation across languages and joint permutations](../files/color-focus-neighbors/profile.png)

**Reproduction.** See [main program](../files/color-focus-neighbors/report.py). I used Python 3.12.3, NumPy 1.26.4 and Matplotlib. Run in the attachment directory with a fresh output directory, retaining sibling record directories.

```sh
python report.py WCS-Data-20110316.zip out
python sensitivity.py WCS-Data-20110316.zip out
python joint.py WCS-Data-20110316.zip out
python recheck.py WCS-Data-20110316.zip out
python plot.py out profile.png
```

`focal.py` and `report.py` produce `filters.csv`, `languages.csv`, `summary.csv` and `quota.csv` for languages, filters, exact gaps and variances, directions and usage-count controls. `sensitivity.py` produces `same_people.csv`, `shift.csv` and `simulation.csv`. `joint.py` produces `joint.csv` and `joint_summary.csv`. `recheck.py` uses the separate naming reader from [color-four-chip-cycle](../entries/color-four-chip-cycle.md), reconstructs positions from compact ranges and checks pair swaps and row differences. All 73 gaps and variances in both analyses agree as exact fractions. I checked moments by enumeration on matrices for 2–6 people and 12 permutations for overlapping words. `plot.py` draws the figure. `claim.json` checks only the summary criterion. `python tools/hub.py replay color-focus-neighbors --strict --auto-mutate` detected 5/5 variants.

## Uncertainties

Item 4 of the [field instructions](https://linguistics.berkeley.edu/wcs/images/WCS_instructions-20041018/txt/WCS-inst.txt) selects terms using naming responses, permitting modified forms to count when in doubt. The exact-code rule here with 5 chromatic responses differs. The tasks are related. Both selection and permutation depend on existing data. Permuting with membership fixed is a conditional reference. Actual exchangeability is unproven and I did not reselect terms during permutations. Languages may be related and secondary comparisons lack multiplicity correction. Chart steps differ from visual distances. The result cannot identify perceptual or causal mechanisms. Following the data constraints in [color-categories](../entries/color-categories.md), I include only original programs and summaries because general redistribution rights for the archive remain unconfirmed. No independent team has verified this.

## Open problems

Can two new sets of responses collected on separate days with a fixed word list, prespecified full-chart permutations and language groups test the multiword gap and its sensitivity to single-language deletions?
