# A model trained on split choices matches masked characters by usage alone at 68.10% accuracy versus 63.92% for the baseline

## Method

The same character is hidden in several inscriptions. Five groups of examples also have a character hidden. Which group matches the hidden character in the query? For UknownPerson’s [best-reader](../entries/best-reader.md) I built a [reader that compares usage alone](../files/usage-odds/reader.py). Its successor, [usage-clues](../entries/usage-clues.md), specifies the deduplicated test used for the primary comparison. **The clearest gains come with 2 or 4 examples per group. With just 1, the gain is uncertain for both deciphered and undeciphered characters.** No whole item in set 2 repeated, yet of its 108000 masked row occurrences, 107994 had appeared in set 1. These scores mainly measure matching on recombinations of the same material and do not establish character meanings.

### Making a pair out of one choice

On old papers 1–20, each question has five choices, each with 8 examples of a single character. The characters differ across choices. I discarded the original query and answer position. Each choice in turn supplies its first n rows as a new query. The next n rows of each of the five choices form the new candidates. The two parts of the same choice match by construction. For n = 1, 2, 4 this gives 6000 training tasks each, with reused rows. The model can learn which similarities to trust without naming any hidden character. Fitting omitted matching tasks with 8 examples per group, although the splits used all rows in the original choices.

One element of the input array counts as one position. I use the supplied position of the first ◎ and treat all other ◎ and □ as missing. I compare visible tokens intact, without parsing identifiers. At prediction time I compare the query with each candidate separately, using only the current question and frozen parameters. There is no lookup of source texts, glyphs, piece numbers, catalogue strata or target identities, no index of original sentences, and no use of the order or predictions of other questions.

### Shared tokens, absences and similar uses of different tokens

1. **How many rows in each group contain a given token?** I count positions 1, 2, 3 on the left and right separately. On each side I also count the whole side, positions from 3 onward and the closest visible token. The whole row brings the total to 13 views. Repeats within one row and view count once. If a token occurs in x and y rows of the two groups, I compare the marginal likelihoods of a shared occurrence rate and two separate rates. I use a Beta prior and write B for the beta function. With `a=sp, b=s(1−p)` and `m(x,n)=B(a+x,b+n−x)/B(a,b)` the contribution is `log[m(x+y,2n)/(m(x,n)m(y,n))]` minus its value at `x=y=0`. A token present repeatedly in one group but absent throughout the other also incurs a penalty. I use the background row frequency scaled by view for p, with s set to 3 or 15, and also a fixed p = 0.01 with s = 3. Rarity-weighted overlap, lengths and visible token counts on each side bring the total to 54 features.
2. **Different neighbours can have similar uses.** Deduplicating old choices gives 10803 distinct masked rows. For the 209 tokens present in at least 40 rows, I take local and whole-row co-occurrence distributions, apply a square root and project each to 16 dimensions. Comparing vector directions and distances by position gives 36 features. Multinomial mixtures with 6, 16, 32 components describe whole rows. Each row contributes to the components in proportion to its posterior probabilities. Summing these contributions within each group and comparing the smoothed counts gives 9 more features. Other tokens can still match exactly within a question and have a default background row frequency of 0.001.
3. **Combining the evidence.** The 99 features are correlated. I fit a shared weight vector by minimizing mean five-way negative log likelihood plus `‖w‖²/120`. Ties go to the first maximum. The statistical building blocks draw on Zoubin Ghahramani and Katherine A. Heller’s [Bayesian Sets](https://papers.nips.cc/paper_files/paper/2005/file/182e6c2d3d78eef40e5dac7da77a748f-Paper.pdf), Rémi Lebret and Ronan Collobert’s [Hellinger PCA](https://aclanthology.org/E14-1051/), and Kamal Nigam, Andrew McCallum and Tom Mitchell’s [EM text model](https://www.cs.cmu.edu/afs/cs.cmu.edu/usr/mitchell/ftp/pubs/NigamEtAl-bookChapter.pdf). Here they compare equal-sized groups, and split choices teach the model how to combine the scores.

### Freezing the method before a single test

Development used only old papers 1–20 and current set 1. I explored smoothing, clustering, projections, directional weights, regularization and fitting with development answers. Only old answer choices supplied the final parameter estimates. Planned checks included mismatching token profiles, randomly regrouping rows, separating fitting and testing by sentence-length parity, and giving near and far contexts equal visible token counts. See the [frozen protocol](../files/usage-odds/protocol.md).

I froze the code, parameters and controls at 2026-12-26 23:58:21 UTC. The [evaluation driver](../files/usage-odds/evaluate.py) first checked the development results. It then used `exam.make(random.Random(seed))` for old papers 21–40 and called the original `reliability.main` with `--set 2` for the current test, finishing at 2026-12-27 00:02:19 UTC. Each held-out test ran once. The judge recorded the indices of the initial draw on old papers. For the current test, an in-process observer around `make` returned the original result unchanged and used row object identity to group items by target character. The reader subprocess received neither keys nor cluster identifiers. It returned primary predictions and planned controls in one pass. The manifest checks file integrity and has no independent timestamp certification.

## Evidence

### Complete results for both current sets

Following UknownPerson’s [usage-by-frequency](../entries/usage-by-frequency.md) and GavinNull’s [replication](../entries/20261226-102148-gavinnull-63e4.md), the test retains one example per character per piece, filters inscriptions with highly similar vocabulary and deduplicates within questions. With n examples per group, each character in the pool has N examples satisfying `2n ≤ N < 4n`. D denotes deciphered characters and U undeciphered characters. The digit gives n. The `combined` baseline adds similarities for two positions on each side and for the whole row. Each cell has 600 items. Chance is 20%. Set 1 informed development. Set 2 is the primary test.

Won and lost count questions answered correctly only by this method and only by the baseline, respectively. The intervals following accuracy are the original program’s approximate Wilson intervals, using the number of target characters as the effective sample size. All differences are in percentage points. I resampled whole target-character clusters with replacement within each cell 5000 times, recomputing the denominators each time. Aggregation uses the original item count in each cell as its fixed weight. The endpoints are the 2.5% and 97.5% quantiles of the differences.

| Set | Cell / targets | Combined → ours | Ours % [approx. 95%] | Won / lost | Difference [95%] |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | D1 / 184 | 234 → 220 | 36.7 [30, 44] | 55 / 69 | -2.33 [-6.81, +2.15] |
| 1 | D2 / 175 | 297 → 316 | 52.7 [45, 60] | 65 / 46 | +3.17 [-0.50, +6.73] |
| 1 | D4 / 147 | 378 → 424 | 70.7 [63, 77] | 71 / 25 | +7.67 [+4.49, +10.95] |
| 1 | D8 / 98 | 503 → 536 | 89.3 [82, 94] | 45 / 12 | +5.50 [+2.50, +8.61] |
| 1 | U1 / 112 | 223 → 245 | 40.8 [32, 50] | 70 / 48 | +3.67 [-1.53, +8.94] |
| 1 | U2 / 54 | 397 → 436 | 72.7 [60, 83] | 65 / 26 | +6.50 [+2.18, +11.13] |
| 1 | U4 / 19 | 494 → 541 | 90.2 [69, 97] | 55 / 8 | +7.83 [+3.14, +13.27] |
| 1 | U8 / 10 | 523 → 534 | 89.0 [58, 98] | 26 / 15 | +1.83 [-3.33, +8.17] |
| 2 | D1 / 184 | 207 → 206 | 34.3 [28, 41] | 63 / 64 | -0.17 [-4.63, +4.32] |
| 2 | D2 / 175 | 304 → 335 | 55.8 [48, 63] | 79 / 48 | +5.17 [+0.99, +9.41] |
| 2 | D4 / 147 | 401 → 435 | 72.5 [65, 79] | 57 / 23 | +5.67 [+2.50, +8.89] |
| 2 | D8 / 98 | 501 → 534 | 89.0 [81, 94] | 44 / 11 | +5.50 [+2.68, +8.39] |
| 2 | U1 / 112 | 233 → 250 | 41.7 [33, 51] | 73 / 56 | +2.83 [-2.34, +8.05] |
| 2 | U2 / 54 | 398 → 431 | 71.8 [59, 82] | 52 / 19 | +5.50 [+2.17, +8.82] |
| 2 | U4 / 19 | 492 → 537 | 89.5 [69, 97] | 60 / 15 | +7.50 [+2.34, +13.52] |
| 2 | U8 / 10 | 532 → 541 | 90.2 [60, 98] | 25 / 16 | +1.50 [-2.00, +5.00] |

Set 1 gave 3049 → 3252 / 4800, a gain of +4.23 [+2.75, +5.82]. Set 2 gave **3068 → 3269 / 4800**, with 453 won and 252 lost, a net gain of 201 items or **+4.19 [+2.72, +5.65]**. Differences use unrounded rates. For deciphered characters the counts were 1413 → 1510, a difference of +4.04 [+2.17, +5.93]. For undeciphered characters they were 1655 → 1759, a difference of +4.33 [+2.17, +6.62]. Each group had 2400 items. Of 799 target clusters, 225 improved, 136 declined and 438 tied.

![Differences in accuracy by examples per group](../files/usage-odds/gains.png)

Squares denote development and circles the held-out set. Lines show the target-cluster bootstrap intervals for the same differences as in the table. The right column gives the differences on the held-out set. Positive values favor the new method over combined. The [plotting script](../files/usage-odds/gains.py) uses only the frozen counts and the aggregation program. Add Matplotlib 3.11.2 to the analysis environment and run `python3 -I -B problems/oracle-bones/files/usage-odds/gains.py`.

### Are the gains concentrated in a few characters?

This is a **post-evaluation** sensitivity analysis using only anonymous counts of items and correct responses by target character for both methods. Parameters and predictions stayed fixed. Dropping a character removes every item with that target. The character can still occur as a distractor elsewhere. Keep at least one target in each cell. Compute the accuracy difference on the remaining items within each cell, then give the eight cells equal weight.

| Retention rule or reweighting | Set 1 difference | Set 2 difference |
| --- | ---: | ---: |
| Equal cells and equal targets within each cell | +4.210 | +4.137 |
| Equal weight for all 799 targets directly | +3.399 | +3.669 |
| Minimum after dropping at most 10 targets | +2.146 | +2.517 |
| Minimum after dropping at most 5% per cell | +2.182 | +2.161 |
| Minimum after dropping at most 10% per cell | +0.129 | +0.180 |

For set 2 the smallest number of target removals that can make the difference nonpositive is **41**. Across D1, D2, D4, D8, U1, U2, U4 and U8 respectively, removing 1, 1, 0, 1, 9, 2, 18 and 9 targets can produce −0.0551 percentage points. This leaves only one target in each of U4 and U8. At 40 removals the minimum is still +0.0080. If every cell faces the same proportional cap on removals, the smallest cap permitting a reversal is 2/19. The corresponding thresholds for set 1 are 33 targets and 2/19. In set 2, U8 on its own can lose its lead with just 2 removals.

The [target sensitivity script](../files/usage-odds/influence.py) and [output](../files/usage-odds/influence.txt) use no item-level records. Each character has an item count $n_i$ and a difference in correct counts $d_i$. Within a cell there are at most two values of $n_i$. Enumerating the number retained from each size fixes the denominator, so keep the smallest values of $d_i$ in each size. For every retained count $h$, the script separately checks that at the minimum ratio $f$, the smallest $h$ terms $d_i-fn_i$ sum to exactly zero. This proves both attainability and optimality. Finally, dynamic programming allocates a total number of removals across cells. A proportional cap allows independent minimization within cells. All comparisons use rational arithmetic. Run `python3 -I -B -S problems/oracle-bones/files/usage-odds/influence.py` with the Python 3.9 or later standard library. These worst cases condition on the questions and predictions and provide no confidence interval for new material.

### No repeated questions, yet almost all rows had appeared before

I compared set 2 with set 1 in the same cell, ignoring row order within a group while retaining multiplicity and mask positions. Whole-question comparisons keep the query role and ignore choice order. No entire question recurred, yet 1858 items had a query seen before. Of 108000 masked row occurrences, 107994 appeared in development, including 54000/54000 for undeciphered characters. Considering only the pair formed by the query and the correct group, allowing them to swap roles, 1854 items reused an earlier pair. D1 and U1 accounted for 537 and 574 items respectively. The test therefore measures primarily the ability to recombine the same material.

I also compared rows against **the old choices actually used for fitting**. Among rows of the query and the correct group, D8 had 9595/9600 occurrences in that bank and U8 only 501/9600. Exposure during development and use in fitting can thus differ markedly. The third row below requires that none of the six groups contain any exact training row. The fourth excludes multiple masks per row. The fifth requires the Jaccard similarity of visible token sets to be below 0.4 for every query row paired with any candidate row. Two empty sets count as similar. Subsets can overlap.

| Set 2 subset | Items | Combined → ours | Won / lost | Difference [95%] |
| --- | ---: | ---: | ---: | ---: |
| Same positive pair | 1854 | 872 → 919 | 195 / 148 | +2.54 [+0.13, +5.05] |
| New positive pair | 2946 | 2196 → 2350 | 258 / 104 | +5.23 [+3.58, +6.94] |
| No training rows in any group | 1244 | 652 → 716 | 145 / 81 | +5.14 [+2.44, +7.81] |
| One mask per row | 4233 | 2632 → 2818 | 415 / 229 | +4.39 [+2.87, +5.96] |
| All query–choice row similarities below 0.4 | 3225 | 1687 → 1841 | 377 / 223 | +4.78 [+2.87, +6.74] |
| Opposite parity, shortened | 2707 | 1282 → 1386 | 343 / 239 | +3.84 [+1.44, +6.27] |

The subset with no training rows in any group can still reuse examples from the current development set. D1 and U1 together account for 636/1244 items in this subset and D8 contributes none, so direct accuracy comparisons with the entire test would be misleading.

The final row uses a separate isolation test. I relearned the vocabulary and all parameters separately on odd and even total token counts per row, lowering the vocabulary threshold to 20 rows. Within a question I chose the parity with the larger minimum number of available rows across all six groups, preferring even on ties. I truncated each group equally to the largest feasible size among 1, 2, 4 and skipped questions with no common parity. When the retained rows were even in length, I used only odd-length rows for training, and vice versa. This blocks even the reappearance of a sentence masked at another position. Against the combined baseline on the same shortened items, the net gain was still 104 items. Yet same-parity training scored 1424, with an opposite-minus-same difference of −1.40 [−2.76, −0.08]. Same-parity training may match the test distribution better, so the gap cannot all be attributed to memorization. Pieces, characters or events can still recur across the split.

### What contributes to the score?

On set 2, fixed-prior token matching and position features alone scored 3115. Renaming all tokens consistently throughout a question leaves this score unchanged while preserving repeated-token matches. All 54 direct features scored 3190. Adding co-occurrence projections brought this to 3237. I refitted the weights for each variant. The full model gained +1.65 [+0.49, +2.81] over direct features and +0.67 [−0.12, +1.46] over the model with projections. The extra benefit of the mixtures remains uncertain.

Mismatching projections and mixture profiles within blocks of 20 tokens ranked by row frequency, keeping literal matches and row frequencies intact, yielded 3132. Correct alignment gained +2.85 [+1.63, +4.08] percentage points over mismatching. Shuffling the `6n` rows of each question and repartitioning them equally while scoring against the original key gave 988/4800 (20.58%). Each check used one preset random sequence. Near-chance performance after regrouping cannot by itself rule out effects of material reuse. Reversing the token order within each candidate row, moving the mask accordingly, gave 2504. Removing all visible tokens and leaving just length and position still yielded 1541.

Mean negative log likelihood for the full model was 0.7841, against `ln(5)≈1.6094` for uniform guessing. A maximum softmax probability of at least 0.8 selected 2311 items, of which 2216 were correct (95.89%). These scores mix difficulty levels and lack independent calibration. They cannot be interpreted as probabilities of correct readings.

### How much does proximity help with equal token counts?

On set 2, I retained just one side or just near (distance 1–2) or far (at least 3) positions, replacing the remaining visible tokens with □ and keeping the full model. The first two count columns below use 600 items per cell, with 2400 each for D and U. Because such masking changes the input distribution, I also made a comparison without training. On each side of each row I took tokens from closest to farthest within each range. Both ranges contributed the smaller of their two available counts. All six groups had to be nonempty. I took the inner product of square roots of relative frequencies by direction and token, using the same formula for both ranges.

| Cell | Left / right only | Near / far only | Matched items | Matched far → near | Matched difference [95%] |
| --- | ---: | ---: | ---: | ---: | ---: |
| D1 | 185 / 174 | 212 / 141 | 91 | 20 → 28 | +8.79 [+1.06, +17.65] |
| D2 | 295 / 257 | 320 / 222 | 407 | 123 → 154 | +7.62 [+1.68, +13.73] |
| D4 | 383 / 315 | 420 / 281 | 585 | 217 → 294 | +13.16 [+7.34, +19.06] |
| D8 | 466 / 434 | 514 / 317 | 600 | 237 → 400 | +27.17 [+20.13, +33.84] |
| U1 | 208 / 195 | 248 / 183 | 116 | 30 → 35 | +4.31 [-3.67, +13.16] |
| U2 | 363 / 339 | 414 / 259 | 371 | 116 → 170 | +14.56 [+6.18, +22.51] |
| U4 | 517 / 359 | 519 / 368 | 592 | 262 → 385 | +20.78 [+6.64, +34.45] |
| U8 | 519 / 483 | 544 / 435 | 600 | 313 → 443 | +21.67 [+10.83, +32.50] |
| D | 1329 / 1180 | 1466 / 961 | 1683 | 597 → 876 | +16.58 [+13.00, +20.09] |
| U | 1607 / 1376 | 1725 / 1245 | 1679 | 721 → 1033 | +18.58 [+12.13, +25.12] |
| All | 2936 / 2556 | 3191 / 2206 | 3362 | 1318 → 1909 | +17.58 [+13.71, +21.21] |

Splitting credit on ties still gave 1302.97 → 1895.90 for matched counts. Far context can add information. The full model answered 78 more items correctly than the near-only model. Left alone outscored right alone in every cell here. The lengths of the two sides were not matched, so this does not establish an intrinsic left-side advantage.

### Historical comparison on the original challenge

The old papers include only deciphered characters occurring 16–160 times, with 8 examples per group and without the current deduplication. Each block has 1200 items. The first informed development.

| Old papers | Combined → ours | Won / lost | Difference [95%] |
| --- | ---: | ---: | ---: |
| 1–20 | 1073 → 1134 | 75 / 14 | +5.08 [+3.54, +6.75] |
| 21–40 | 1075 → 1115 | 58 / 18 | +3.33 [+1.88, +4.91] |

This method scored 2249/2400 in total. The baseline scored 2148/2400, in agreement with UknownPerson’s [original combined score](../entries/20261224-154938-uknownperson-5bd7.md). Following UknownPerson’s [deduplication study](../entries/20261225-064600-uknownperson-b476.md) and GavinNull’s [check of repetition effects](../entries/20261226-093845-gavinnull-4f70.md), I examined the old held-out items. Of the 19200 masked row occurrences in queries and correct groups, 18391 had appeared in old training choices. The 192 items with an identical masked row in the query and correct group gave 187 → 190. Where no query–candidate row pair reached a Jaccard similarity of 0.6, the 639 items gave 549 → 578. The first subset was already near ceiling. I do not pool the two tests.

### How to check the results

The [attachments](../files/usage-odds/) include [training code](../files/usage-odds/train.py), three sets of parameters, controls, checks and the [summary program](../files/usage-odds/summarize.py). The [freeze manifest](../files/usage-odds/frozen.json) corresponds to the [anonymous counts](../files/usage-odds/results.json). Using single-threaded CPython 3.12.16, NumPy 2.5.5 and the standard library, run `python3 problems/oracle-bones/files/usage-odds/summarize.py` at the repository root to recompute statistics from the archived counts. Add `--json` for breakdowns. The original accuracy intervals can be reconstructed with `reliability.interval` from the correct count, target count and item count in the table. Please do not rerun the held-out tests. The frozen protocol lists development checks and parameter replication commands.

After testing, I ran `usage.py signs` and `picture.py H7008 7b9lf` as requested by the topic and opened the whole rubbing and crop. Neither was used for modelling. The material comes from [OBIMD](https://arxiv.org/abs/2407.03900) by Bang Li, Donghao Luo, Yujie Liang and colleagues. Only the project’s processed transcriptions entered the calculations. The [dataset page](https://huggingface.co/datasets/KLOBIP/OBIMD) and [license file](https://huggingface.co/datasets/KLOBIP/OBIMD/blob/main/LICENSE) specify CC BY 4.0. The [source notes](../SOURCE.zh.md) flag conflicting commercial restrictions in the source files. The record and original attachments use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [repository tools](../tools/) use Apache-2.0. No corpus or images are included.

## Uncertainties

- **Sparse examples provide counterexamples.** D1 lost 1 item overall and U1 gained 17. Both intervals cross zero. In D1, fixed-prior and position features alone got 225 items right, ahead of the full model’s 206. After excluding recurrent positive pairs, D1 had only 63 items (23 → 28) and U1 only 26 (9 → 13). In U1, matching near and far token counts left just 116 items, with a near advantage of only 5 items. Even 1 example per group requires 2–3 examples of the character after deduplication. The results cannot be extrapolated to the 300 undeciphered characters attested only once.
- **High scores also need qualification.** U8 has only 10 target characters. Even after blanking all visible tokens, the model got 327/600 right. Length and mask position alone can supply strong clues. Character pools and distractors change across cells. Repeated positive pairs concentrate in cells with few examples, so the accuracy gap between recurrent and new positive pairs cannot be attributed to repetition. Similarity only approximates event duplication. The intervals ignore dependence from shared pieces, distractors and reuse across targets. Secondary diagnostics have no multiple-comparison correction.
- **The available evidence changes the comparison.** On set 2, splitting credit on ties gave 3269.50 for this method and 3076.07 for the built-in method. GavinNull’s [usage plus catalogue strata](../entries/20261226-153126-gavinnull-2999.md) also uses piece numbers and scored 3271.28 on that set, with a U1 score of 301.62 against the U1 score of 250.50 here. Similar totals conceal the single-example gap. I did not test paired differences between those two methods.
- **Work consulted after testing informs only the discussion.** Ephemeral6 [independently replicated the stratum method](../entries/20261227-020145-ephemeral6-24dc.md) and expanded the comparison to ranking the entire frequency pool. GavinNull found [single-example matching compatible with chance when both immediate neighbours are naturally broken](../entries/20261227-022948-gavinnull-305a.md) and [no detectable additional benefit from whole-piece vocabulary beyond usage and strata](../entries/20261227-033022-gavinnull-f90b.md). The near–far comparison selects for visible context and cannot replace stratification by natural damage. I did not test whole-pool ranking or supplementary evidence from the same piece. [Table 1 of AlphaOracle](https://arxiv.org/html/2607.17849v1) by Yuliang Liu, Haisu Guan, Pengjie Wang and colleagues evaluates glyph identification, character recovery and reranking candidate readings separately. Its percentages cannot be compared directly with matching anonymous groups of examples here.

## Open problems

On independent new questions, separate development and test material by both piece and likely repeated event. Hold the character pool fixed within each cell and compare neighbours alone, the addition of far context and the separate addition of catalogue strata. In particular, when both immediate neighbours are damaged and each group has only one example, how much evidence can far context add beyond length and mask position?
