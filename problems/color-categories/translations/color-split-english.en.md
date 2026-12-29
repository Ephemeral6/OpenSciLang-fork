---
statement: For two equally likely predictions symmetric about their mean, if the target is u from the mean and half the prediction gap is h, the mean absolute error equals the larger of u and h.
method_name: Mean absolute error of two symmetric predictions
method_description: Average the two absolute distances and check the maximum formula for targets inside and outside the interval between the predictions.
---

# Separating English samples improves the worst Himba pairing but leaves mean absolute error unchanged for 949 of 1137 colour pairs

## Method

The [World Color Survey donor pairing study](../entries/color-donor-mix.md) found that pairing across regions at fixed inclusion probabilities can reduce average error while the worst case can deteriorate. Here I change charts and ask about grouping or separating two English samples. I had seen [same-colour repeats](../entries/color-repeat-pairing.md), [French switches across neighbours](../entries/color-repeat-neighbors.md), sample sizes and eligible edge counts. Before comparing aggregate distances across samples on this dataset I wrote down the two rules, target, mean and tail criteria, edge identities and sensitivity checks locally. There was no public preregistration. The range under changing targets, stratified mismatching and extreme examples are post hoc.

**Data.** [Mylonas et al., CHI 2026](https://doi.org/10.1145/3772318.3791626), [OSF release](https://doi.org/10.17605/OSF.IO/3BQMP), CC BY 4.0, `SCF.zip` version 1, 2026-02-03. The [reader and checksum](../files/color-repeat-pairing/source.py) match 70052 responses from `processed_combined_data.csv` by stimulus number and RGB to the 600 colours in `train_data_with_cam16_ucs.csv`. No blank term or ID. I keep the authors' cleaned strings without translation, synonym pooling or imputation. IDs are local to each sample.

Take the nearest 10 neighbours in CAM16-UCS Euclidean distance on the full chart, excluding self and breaking ties by increasing stimulus number. Include a pair if either endpoint lists the other. This gives 3510 distinct pairs. Then require at least 10 distinct IDs in each sample at both ends, leaving 339 colours and 1137 pairs. No replacement by more distant neighbours. The table counts responses and distinct IDs, with the last two columns restricted to colours used.

| Sample | Responses | IDs | Responses used | IDs used |
|---|---:|---:|---:|---:|
| A American English | 9522 | 526 | 5599 | 526 |
| B British English | 9372 | 544 | 5515 | 543 |
| C French | 11729 | 92 | 6895 | 92 |
| D Greek | 7342 | 426 | 4727 | 425 |
| H Himba | 32087 | 55 | 18140 | 55 |

**Within each sample.** At each colour draw $k=10$ IDs uniformly without replacement, then one of that ID's answers for the colour uniformly. Draw independently at the two ends even when IDs overlap. This differs from using the same people at both ends in the World Color Survey. Let $N_{it}$ count draws of term $t$ at colour $i$. Expected total variation $\tfrac12\sum_t|p_{it}-p_{jt}|$ between empirical naming proportions is

$$
D_k=1-\frac1k\sum_t\sum_{r=1}^k
\Pr(N_{it}\ge r)\Pr(N_{jt}\ge r).
$$

For each term the overlap count is a sum of indicators that both counts reach successive integer thresholds. First draw one response per ID. An independent Bernoulli sum gives the distribution of the total number of IDs using the term. Then take a hypergeometric subsample. This removes Monte Carlo error but retains small-sample effects. With two IDs per endpoint and both endpoints half red and half blue, $D_1=1/2$ while $D_2=0$.

**Forecasting the whole chart.** Each letter denotes a sample's $D_{10}$. Predict by averaging two sources. Grouping picks AB or CD uniformly. Separating picks AC, BD, AD or BC uniformly. Each source has inclusion probability $1/2$. Choose one pairing for the entire chart to predict H, with no fitting. Calculate mean absolute error (MAE) weighting neighbouring colour pairs equally, then the expectation and the worst 10% mean over donor draws. Each draw has mass at least 25%, so the latter is the maximum MAE. Joint improvement requires both to decrease strictly.

**Where improvement is possible.** The three complementary partitions are AB and CD, AC and BD, AD and BC. On a given edge every partition has predictions symmetric about $\mu=(A+B+C+D)/4$. Denote their respective half-spreads by $h_0,h_1,h_2$ and set $u=|H-\mu|$. Mean absolute error for each partition is

$$
L(u,h)=\tfrac12(u+h+|u-h|)=\max(u,h).
$$

Thus grouped minus separate gives $\Delta=L(u,h_0)-[L(u,h_1)+L(u,h_2)]/2$, positive for a benefit from separation. If the target lies outside or on the endpoints of the six-forecast range, all three terms equal $u$. If $h_0$ is largest, separating cannot hurt, and conversely if smallest. For squared error the difference is always $h_0^2-(h_1^2+h_2^2)/2$, eliminating the target entirely.

## Evidence

| Donor rule | MAE by pair | Mean MAE | Worst 10% |
|---|---|---:|---:|
| Group | AB 0.270038, CD 0.214516 | 0.242277 | 0.270038 |
| Separate | AC 0.223636, BD 0.256413, AD 0.254151, BC 0.226252 | 0.240113 | 0.256413 |

Separation meets both criteria, reducing the mean by 0.002164 (0.89% relative) and the worst by 0.013625. It also excludes the best pairing, CD. Using all four donors would give MAE 0.237242. Both rules predict 0.577883 on average, above H's mean of 0.379014. Squared error drops by 0.001268, a result requiring no H responses at all.

![Pairing errors and edge outcomes](../files/color-split-english/pairing.png)

- H is below every prediction on 857 edges and above every prediction on 92, giving 949 exact ties. The 188 interior edges average a gain of 0.013086, with 104 better and 84 worse. Selecting extremes post hoc, colours 610 and 793 improve by 0.168055 while 1112 and 1131 worsen by 0.082566.
- On 456 edges $h_0$ is strictly largest, with 94 improvements and the rest ties. On 340 it is strictly smallest, with 46 losses and the rest ties. Allowing H to vary freely over $[0,1]$ on each edge permits mean improvements from −0.018121 to 0.024231. It suffices to optimize each edge at $u=0,h_0,h_1,h_2$ since the function is piecewise linear, its last segment constant and these knots attainable. The new values need not come from a common naming table.
- Across 55 single H ID omissions the mean gain spans 0.001974 to 0.002265. Removing each colour and its incident edges without replacing neighbours gives 0.001902 to 0.002300 in 339 runs. Both criteria hold throughout. Splitting stable ranks of distance and midpoint lightness separately into quarters, the mean and tail improve within every quarter.
- Both criteria also hold in 9 variants using just the 30 H IDs covering all 600 colours, nearest 5 or 20, mutual nearest 10, drawing 5 IDs with the original or relaxed threshold, directly using all ID-averaged term frequencies with or without the threshold, and drawing 10 response rows without replacement. Yet using all IDs directly on the original edges gives a mean gain of just 0.000179 with 31 edges better and 43 worse. Mean gain and win count can point in opposite directions.

**Shuffling the target.** Split stable ranks of distance and midpoint lightness separately into equal-frequency bins. In each intersection independently permute H edge values uniformly. For a block of $n$ edges form a matrix $M$ of losses or differences for each edge against every possible target. The expected assignment sum equals the matrix sum divided by $n$. Subtract row and column means from each element and add back the grand mean. The residual $R$ has zero row and column sums. Expanding the second moment, same-row terms contribute $\sum R_{ij}^2/n$ and distinct-row terms $\sum R_{ij}^2/[n(n-1)]$, for total variance $\sum R_{ij}^2/(n-1)$, zero for a singleton. Sum block variances and convert to a standard deviation of the chart mean.

| Bins per axis | Expected shuffled gain | Shuffled SD | Observed minus expected |
|---:|---:|---:|---:|
| 1 | 0.001826 | 0.000458 | 0.000338 |
| 2 | 0.001948 | 0.000452 | 0.000216 |
| 4 | 0.002018 | 0.000445 | 0.000146 |
| 8 | 0.001881 | 0.000426 | 0.000282 |

With 4 bins per axis, for example, correct alignment beats expected mismatched MAE by 0.004697 (grouped) and 0.004843 (separate). Subtraction leaves only 0.000146 extra improvement. Observed gain is within one shuffled standard deviation of expectation under each scheme. A pairing benefit alone therefore gives little support for attributing it to shared boundaries on particular edges.

**Reproduction.** Run the following in the [attachment directory](../files/color-split-english/design.py). I used Python 3.12.3 and NumPy 2.5.5, with Pillow and Matplotlib fonts for the plot. `design.py` handles sampling, enumerates toy examples and tests identical and disjoint vocabularies. `evaluate.py` checks both signs, equal predictions, marginal weights and the squared error identity. It writes `samples.csv` (samples), `edges.csv` (colour numbers and distances), `main.csv` (primary results), `pairs.csv` (donors), `bands.csv` (strata), `sensitivity.csv` (variants) and `omissions.csv` (deletion ranges). Floating differences within `1e-12` count as ties.

`exact.py` shares the raw reader and rebuilds neighbourhoods with integer-scaled squared distances. If ID $v$ has empirical probability $p_v$ of using a term, the coefficient of $z^k x^r$ in $\prod_v[1+z(1-p_v+p_v x)]$ divided by $\binom Nk$ gives the probability of drawing the term $r$ times, where $N$ counts IDs for this colour. This rational recomputation of primary values differs from floating results by less than `3e-16` across all edges of all five samples. `exact.csv` gives signs, ties and attainable ranges. `permutation.py` produces `permutation.csv` and checks means and variances against all permutations of a matrix of order four. `plot.py` draws `pairing.png`. `claim.json` tests only the symmetric two-point formula.

```sh
python -B ../color-repeat-pairing/source.py SCF.zip
python -B evaluate.py SCF.zip out
python -B exact.py SCF.zip out
python -B permutation.py out
python -B plot.py out pairing.png
```

## Uncertainties

With two English samples and equal sample weights, English accounts for half the prediction on average. This comparison of four fixed sources and one target cannot repeat the original regional sampling. Online input versus offline spoken Himba responses, vocabulary cleaning, missing responses and chart density can all matter. IDs need not represent independent people. Edges share endpoints and mismatching breaks that dependence. Neither deletion ranges nor shuffled standard deviations are population confidence intervals. Visual discrimination and causal roles of linguistic relatedness or communicative need were not measured.

## Open problems

After controlling for colour distance, position and naming concentration at each stimulus, can naming differences **between** colours in other samples still reduce error on unseen colours and another set of target IDs? Improvement restricted to shared training stimuli would undermine that transfer interpretation.
