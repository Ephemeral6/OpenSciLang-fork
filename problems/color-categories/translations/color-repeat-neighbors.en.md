---
statement: If independent response draws within IDs give switch rate R, optimal within-ID pairing gives F and the pooled minimum is D, with R>D, the fraction of the gap removable within IDs is (R−F)/(R−D).
method_name: Share removable by pairing within fixed IDs
method_description: Subtract F from R and divide by the initial gap between R and D.
---

# Within-ID rematching can remove 50.82% of the French neighbouring-colour switching gap, but the halfway result is fragile

## Method

The [World Color Survey switching study](../entries/color-switch-counts.md) asked how much switching between adjacent colours could be explained by variability on repeats of the same colour. The [repeat pairing study](../entries/color-repeat-pairing.md) measured a single stimulus at a time, and the [fixed-count study](../entries/color-repeat-margins.md) examined reassignments across IDs. Here I use colours with repeated records at both ends, fixing **all empirical name frequencies** within each ID at each colour. I vary only the pairing across ends and test whether it can remove at least half the gap between independent within-ID draws and the pooled minimum switch rate.

**Data and screening.** [Mylonas et al., CHI 2026](https://doi.org/10.1145/3772318.3791626), [OSF data](https://doi.org/10.17605/OSF.IO/3BQMP), CC BY 4.0, `SCF.zip` version 1, 2026-02-03. I used the [previous reader](../files/color-repeat-pairing/source.py) and checksum and aligned 70052 records in `processed_combined_data.csv` with 600 samples in `train_data_with_cam16_ucs.csv` by colour ID and RGB. No blank IDs or names. I kept the cleaned full strings without further merging or imputation. IDs are local to samples and may not uniquely identify independent people.

Retain ID-colour cells with at least two records. Despite 9522, 9372 and 7342 responses in American English, British English and Greek, each ID repeats at most one stimulus. The 32087 Himba records have no repeat cells. Only French permits this comparison. Its 11729 records and 92 IDs include 2094 repeat cells, with 86 IDs repeating several colours.

I knew the same-colour statistics, coordinates and eligible pair counts. Only 9 pairs qualify at 1 nearest neighbour. Before comparing names across colours I recorded the primary neighbourhood, score, halfway threshold and sensitivity tests including deletions locally, without public preregistration. Joint attainability and pooled distances after single draws are post hoc. Find neighbours among the 600 colours by Euclidean distance in the three supplied CAM16-UCS coordinates. Include a pair if either endpoint is among the other's 10 nearest, breaking ties by ascending colour ID and excluding self. Each pair needs at least two common IDs with repeats at both ends.

**Three quantities.** Give each common ID equal weight within a pair. Write $p_i,q_i$ for ID $i$'s empirical distributions at the two ends, using all rows if more than two. Write $\operatorname{TV}(p,q)=\tfrac12\sum_t|p_t-q_t|$. Define

$$
R=\overline{1-p_i\cdot q_i},\qquad F=\overline{\operatorname{TV}(p_i,q_i)},\qquad
D=\operatorname{TV}(\bar p,\bar q).
$$

$R$ draws one response independently and uniformly from each end. $F$ is the minimum switch rate preserving IDs, since the overlap for each label can be matched first, leaving only different names. $D$ is the minimum after pooling the ends. With different response counts, pair probability mass, equivalently duplicating units to a common multiple. Optimality and convexity give $D\le F\le R$.

$$
R-D=(R-F)+(F-D).
$$

The first term is removable within IDs. Removing the second to reach $D$ requires cross-ID pairing. Average over colour pairs equally before dividing the first term by the total gap, leaving a zero denominator undefined. This avoids division by small individual gaps.

## Evidence

**Primary result.** There are 66 pairs, 110 stimuli, 47 IDs and 136 ID-pair incidences, using 245 distinct cells and 624 responses. Each pair has 2–3 common IDs and a distance of 3.11–14.73. One ID occurs in up to 16 pairs. $R=51.5875\%$, $F=47.5559\%$, $D=43.6544\%$. Based on unrounded values, of the 7.9331 percentage point gap, 4.0316 can be removed within IDs, leaving 3.9015. The share $31/61$ is just above half. There was no gap for 42 pairs. Of the remaining 24, the first term is larger for 14 pairs and the second for 10.

![Switch rates under three pairings and the within-ID share under alternative screens](../files/color-repeat-neighbors/split.png)

In the table $k$ is the neighbour count. ALL takes every eligible pair, MUT requires mutual top 10, and TWO requires exactly two records at each end. ID gives IDs equal weights and splits each ID's weight among its pairs, recomputing each pair's pooled distributions with the resulting weights. The last three start from 10 neighbours. Response counts deduplicate cells used by multiple edges.

| Rule | Pairs | IDs | Responses | Total gap (percentage points) | Removable within IDs |
|---|---:|---:|---:|---:|---:|
| $k=5$ | 37 | 40 | 373 | 9.31 | 60.32% |
| $k=10$ | 66 | 47 | 624 | 7.93 | 50.82% |
| $k=20$ | 121 | 58 | 1093 | 7.61 | 51.51% |
| $k=40$ | 260 | 70 | 1880 | 5.68 | 49.50% |
| ALL | 3569 | 82 | 4723 | 1.22 | 39.75% |
| MUT | 45 | 43 | 443 | 9.51 | 51.49% |
| TWO | 12 | 16 | 92 | 4.17 | 0% |
| ID | 66 | 47 | 624 | 7.08 | 71.14% |

**Counterexamples.** Only 1 pair has a nonzero gap in TWO and none of it is removable within IDs. Removing an ID and screening again brings the primary share below half in 13 of 47 deletions, spanning 47.30%–55.40%. Keeping ranks fixed without replacing neighbours, 20 of 110 single-colour deletions give below half. Even deleting just one edge gives 12 such cases. The data do not establish that a majority is generally removable.

**Repeat disagreement cannot be directly equated with the removable amount.** Draw two responses without replacement from $m$ records at an endpoint. With empirical distribution $p$, disagreement is $w(p)=m(1-p\cdot p)/(m-1)$. Averaging the two ends, then using the same ID and edge weighting gives $W=35.8676\%$, much larger than the total gap. Since $\operatorname{TV}(p,q)\ge\|p-q\|_2^2/2$,
$$
1-p\cdot q-\operatorname{TV}(p,q)\le (2-p\cdot p-q\cdot q)/2\le (w(p)+w(q))/2.
$$
Thus it supplies an upper bound. Interpreting $R-W$ as an unbiased estimate of half the average squared Euclidean distance between true individual distributions requires conditions such as independent sampling from stable individual distributions at each end.

If one random response per ID and end is retained before pooling, each term has independent sums of Bernoulli variables at the two ends. Convolving the distributions for the expected absolute count differences gives an expected pooled distance of 48.0565%, also different from $F$.

**Can pairings coexist?** The [four-chip cycle study](../entries/color-four-chip-cycle.md) shows that separate optima may not share a table. Post hoc, I built one graph per ID, with the relevant stimuli as vertices and comparisons as edges. I first tried to order each vertex's labels in contiguous blocks on common equal slots, using one arrangement for all edges of that ID. All 113 connected components in the primary analysis admitted such witnesses, checked edge by edge, with at most 30 slots. At 20 and 40 neighbours one component each failed this restricted search.

To remove the block restriction I computed exact joint extrema. For two distributions $p,q$ the maximum switch rate is $1-\sum_t\max(0,p_t+q_t-1)$ by reducing same-name overlap to its unavoidable amount. Drop edges whose two bounds coincide. In each remaining component enumerate states $s$ choosing one label per vertex. Let $c_s$ be the sum over edges of different-name indicators at the original weights. State probabilities $x_s$ are nonnegative, sum to 1 and satisfy $\sum_{s:s_j=t}x_s=p_j(t)$. Minimize and maximize $\sum_s c_s x_s$. Different components can be combined independently since the removed edges are unaffected by the pairing.

Start from the combined cumulative-probability cutpoints of all vertices, changing a label at one vertex at a time, adding zero-weight states for ties. After dropping the last redundant equality at each vertex, differences between adjacent states on this path give independent bases at the respective vertices. Use rational simplex arithmetic, checking the original probabilities, every dual inequality and equality of objectives. After removing fixed edges the primary analysis has 18 components totaling 88 states. The minimum is indeed $F$. The maximum is $30817/55440$, below the average separate upper bounds by $1/792$. All 8 specifications can simultaneously attain their respective $F$. The procedure permits different common IDs on different edges and separate label choices across IDs.

**Reproduction.** Python 3.12 and NumPy, plus Pillow and Matplotlib fonts for plotting. Run from the attachment directory. `neighbors.py` includes the blue/green controls, exhaustive single-draw test and scoring. `analysis.py` produces `groups.csv`, `conditions.csv`, `exact.csv`, `directions.csv` and `deletions.csv` covering selection, specifications, primary fractions, comparison direction counts and deletions. `joint.py` writes the block-order test `joint.csv`. `exact.py` and `simultaneous.py` generate the joint bounds `simultaneous.csv`. A negative control uses a triangle with equiprobable pairs of labels AB, BC, CA. Each edge has minimum switch rate $1/2$, but at most one edge can agree in a state, so the minimum sum is 2. `plot.py` generates `split.png` and `claim.json` replays only the share formula. The seven tables and chart were byte-identical on rerun. No IDs or responses are attached.

```sh
python -B ../color-repeat-pairing/source.py SCF.zip
python -B analysis.py SCF.zip out
python -B joint.py SCF.zip out
python -B simultaneous.py SCF.zip out
python -B plot.py out split.png
```

## Uncertainties

These are constructed pairings. They do not recover presentation order. Eligible pairs are sparse and share stimuli and IDs. IDs may span sessions, and selection depends on prior filtering and response volume. The share cannot be given a causal interpretation in terms of memory, noise or visual discrimination or extended to the World Color Survey. The joint bounds are solved separately for each specification without requiring one distribution to attain them all.

## Open problems

In an independent experiment with randomized order and the same respondents completing and repeating a common neighbourhood of stimuli, would crossing half still depend on neighbourhood size and ID weighting?
