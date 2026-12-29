---
statement: If the row equalities Ax=b and the integer variable bounds are fixed, any price vector y gives an upper bound on c·x by adding y·b to the sum of the largest residual contributions over each variable interval.
method_name: Endpoint bound for a residual linear term
method_description: Add the constant z to the larger of the two endpoint contributions rl and ru.
---

# With name counts fixed by ID and colour, rearranging all French responses can narrow the pairing gap by at most 30.60%

## Method

On identical colour samples, [the preceding study](../entries/color-repeat-pairing.md) found 20.061 percentage points more disagreement across IDs than within IDs in French. If rematching also preserves every ID's use count of every name, can it erase half that gap? The constraint comes from [a World Color Survey study of personal name totals](../entries/color-personal-totals.md). The current comparison concerns repeated naming of one stimulus, whereas the earlier work concerned adjacent chips. I knew the preceding results. Before solving, I recorded the scored-only test and halfway threshold locally without public preregistration. Additional responses, different compensation sets and integer optimization bounds are extensions.

**Data.** [Mylonas et al., CHI 2026](https://doi.org/10.1145/3772318.3791626), [OSF data](https://doi.org/10.17605/OSF.IO/3BQMP), CC BY 4.0, `SCF.zip` version 1 (2026-02-03). Using the prior [reader](../files/color-repeat-pairing/source.py) and [selection](../files/color-repeat-pairing/analyze.py), match all 600 stimuli by number and RGB in `processed_combined_data.csv` and `train_data_with_cam16_ucs.csv`. Keep the full cleaned names without further merging. None of the 70052 released records had blank IDs or names. No imputation. A cell corresponds to one sample, ID and stimulus. Each scored cell must have exactly two responses with distinct response times, with at least two eligible IDs per colour and at least 20 eligible colours per group. IDs need not map uniquely to people.

French has 92 IDs and 11729 records. Scoring uses 90 IDs, 403 colours and 1312 cells totaling 2624 records. American English, British English and Greek have 526, 544 and 426 IDs with 9522, 9372 and 7342 records respectively. Scores use 101, 91 and 62 colours and 223, 208 and 142 double-response cells respectively. Each selected ID in these controls has just one scored cell. Himba has 32087 records from 55 IDs and no repeated stimulus per ID, so is unscored. Each sample is analyzed separately without exchanging names across languages or samples.

**What stays fixed?** Let $x_{uct}$ be the nonnegative integer count of ID $u$ using term $t$ in column $c$. Fix all three sets of sums.

- Summing over terms fixes each cell size, including empty cells.
- Summing over IDs fixes each column's name counts. Split the scored cells and other eligible compensating cells of the same colour into separately conserved columns. This preserves the original scored sample and its name counts by colour.
- Summing over columns fixes each ID's count of every name in the entire movable set. Freeze all records outside it. When other records can compensate, counts by ID within the scored subset may change.

I use the [two-person examples](../entries/color-speakers.md) and the previous pairing definition. For $n$ IDs at a colour, let $w$ be the number of cells with two different names and $K$ the number of differently named unordered pairs among all $2n$ responses. The difference between disagreement for one random response from each of two distinct IDs and direct within-ID disagreement is
$$
d_c=\frac{K-(2n-1)w}{2n(n-1)}.
$$
Take the equal-weight mean $\Delta$ over scored columns only. The target is met if $\Delta$ can fall to half the original value or below.

**Solution.** Initially allow only words appearing in both the column and ID vocabularies. Each variable starts at lower bound 0 and upper bound equal to the smallest of its three margins. For any equation $\sum_i x_i=b$, intersect the bounds for $x_i$ with $[b-\sum_{j\ne i}U_j,b-\sum_{j\ne i}L_j]$ until stable. Connect remaining variables via common equations. For small components enumerate integer values, propagating bounds after every branch. Different components share no mutable cell, so their table counts multiply and score distributions convolve. For larger problems use integer optimization.

## Evidence

**Fixing the scored sample.** Of 2358 candidate French variables, 2334 are fixed by these equations. The remaining 24 occupy only 12 cells in three disjoint components. Each uses two IDs, two colours and two terms and has two feasible count configurations. The 8 tables give $\Delta$ between 19.80454 and 20.10644 percentage points. At most 1.28% of the original gap can be removed. For the other three samples, within the scored set each ID's term counts already specify its only double-response cell, so the gap cannot change. Even with all records in each sample available for compensation, bound propagation leaves no mutable scored cells in the three actual datasets.

**French compensation sets.** P denotes scored cells. The additional labels 1, 2 and 3+ denote unscored cells with one, two and at least three responses respectively. Unfixed counts refer to candidate scored cells after bound propagation and may overstate flexibility. Table counts ignore within-cell order. Dashes indicate no enumeration.

| Movable set | Responses | Unfixed | Tables | Minimum gap (percentage points) |
|---|---:|---:|---:|---:|
| P | 2624 | 12 | 8 | 19.80454 |
| P + 2 | 2920 | 12 | 8 | 19.80454 |
| P + 3+ | 4873 | 35 | 384 | 19.44474 |
| P + 2, 3+ | 5169 | 45 | 3456 | 19.40634 |
| P + 1 | 9184 | 329 | — | 16.36014 |
| P + 1, 2, 3+ | 11729 | 485 | — | 13.92217 |

Allowing all repeat cells, only 40 of 45 candidates can actually change. Adding single responses gives more flexibility than just adding the other repeat cells. With only colour counts fixed, random matching in the prior record has expected gap 0. With every ID's name totals also fixed, none of the six rules can erase half the gap.

**Counts and probabilities.** Of the 8 scored-only tables, 2 have a gap at least as large as observed, giving $2/8$ under uniform tables. If response slots are distinguishable with each feasible filling equally likely, a cell of size $k$ has weight $k!/\prod_t x_{uct}!$ and table weight is the product. After removing a common fixed factor, those two tables have weights 16 and 32 out of 1200, giving tail $48/1200=0.04$. This differs greatly from $6.55\times10^{-67}$ under the previous colour-count-only reference. All three condition on different information.

![Minimum gaps by compensation set and slot weights for the eight tables](../files/color-repeat-margins/margins.png)

**Checking the last row.** For each mutable scored cell enumerate unordered pairs, using one binary variable per option with exactly one selected. Other mutable cells use integer term counts. Separating the $K$ contribution and clearing denominators by $5040$, French gives
$$
\Delta=(1510202-Z)/2031120,\qquad
Z=\sum_c \frac{5040(2n_c-1)}{2n_c(n_c-1)}w_c.
$$
Observed $Z=1102740$. Maximizing $Z$ minimizes the gap. Using all records gives 12028 variables and 8318 equalities. I obtained candidates with [HiGHS](https://pypi.org/project/highspy/), rounded and reconstructed the three margins in integers, then directly counted within- and between-ID comparisons. A feasible $Z=1227426$ changed 169 scored cells in this run.

For constant term $Z_0$ and model $Z=Z_0+c^\top x,\ Ax=b,\ l\le x\le u$, any price vector $y$ gives
$$
Z\le Z_0+y^\top b+\sum_i\max(r_i l_i,r_i u_i),\qquad r=c-A^\top y.
$$
Round relaxation prices to a $10^{-7}$ grid, clear denominators, sum with integers and round the bound down. The initial upper bound of 1227636 left a gap of 210. The program searches for one binary option to branch on. Fixing it to 0 and 1 gives bounds of 1227356 and 1227426 in increasing order. These cases are exhaustive. The larger bound is attained, so the minimum gap is $2719/19530$ and the maximum proportional reduction is $62343/203731$. With only single responses added, the root bound of 1177908 is already attained by an integer solution. The proof requires valid prices and feasibility without relying on an optimizer's optimality status.

**Reproduction and checks.** `tables.py` produces `bounds.csv` and `distribution.csv` for propagation, exact enumeration and slot weights by mode. `optimize.py` produces `optimization.csv` with feasible values and preliminary bounds in both directions. `split.py` finds a fresh solution and searches for the binary split, summarized in `split.csv`. `toys.py` recovers the no-switch and all-switch extremes on two IDs and two colours, with three table slot weights 1, 16 and 1. Exhaustive results on 30 small tables agree with the component method. I checked 38 pricing directions. `claim.json` replays only the single-variable endpoint bound. `plot.py` generates `margins.png`. Use Python 3.12, NumPy and highspy 1.16.1 plus Pillow and Matplotlib fonts for plotting. Run in the attachment directory. Four tables and the figure were byte-identical on rerun. No personal identifiers or rearranged responses are included.

```sh
python -B ../color-repeat-pairing/source.py SCF.zip
python -B tables.py SCF.zip out
python -B optimize.py SCF.zip out
python -B split.py SCF.zip out
python -B toys.py
python -B plot.py out margins.png
```

## Uncertainties

Only the minimum gap is certified exactly under all six rules. With singles alone added or with all records, I have feasible values and outer bounds for the maximum gap without certifying optimality. I did not require any locality between old and new stimuli for an ID using a term or explain the generation of actual responses. An ID may combine sessions and the data were filtered. Preserving frequencies can lock in preferences together with some repetition, so a narrow feasible range can reflect strong constraints. The remaining fraction cannot be attributed to memory or perception.

## Open problems

Would the minimum gap remain positive if only each ID's vocabulary were fixed, allowing frequencies to change?
