---
statement: With all previous votes fixed, a new station turns a nonmajority into a strict majority exactly when the original vote was tied and the new station fires.
method_name: Change to a strict majority upon adding one station
method_description: Check that 2v is at most n and 2(v+h) exceeds n+1. Derive the expected result from an initial tie and the incoming vote.
---

# Two wind threshold sets can isolate 52 of 136 December pairs and three can isolate 69

## Method

The unrestricted monotone rules in the [previous study](../entries/qbo-month-placebos.md) could retrospectively isolate 79 December pairs. If each rule has a limited number of threshold sets, are the historical targets 2015-12 and 2019-12 especially easy to identify?

**Scope.** I had seen the two Singapore reversals, the complete station-month table and the [optimal radii](../entries/qbo-monotone-margin.md) of the historical targets. I first planned locally to compare all 136 pairs of the 17 Decembers and examine the 8 pairs with the same 48-month gap. Refit for each pair. Only its two selected months should raise alarms. All other scorable months must stay silent, including months outside December and unselected historical targets. Compare common rules with at most 1, 2, 3 or any number of threshold sets and find the maximum robust radius in each case. I examined changes at a single station and pairs attaining the unrestricted limit after seeing sensitivity to sample composition. These analyses are exploratory.

**Data.** I only read the [station-month table](../files/qbo-transfer-test/primary.csv) of the [transfer study](../entries/qbo-transfer-test.md) and did not reprocess soundings. Following the [topic](../entries/qbo-disruptions.md) and [fixed station list](../files/qbo-matched-neighbours/sites.csv), the original processing was as follows. Inputs came from the [NOAA IGRA 2.2](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive) station archives of Durre and colleagues. Only derived results and programs accompany this record under the [data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy).

- From 1990-01 to 2025-12, within 2000 km of Singapore and absolute latitude at most 10 degrees, 66 candidate stations remained after excluding Singapore SNM00048698. Use nominal 00 and 12 UTC. Divide Pa by 100 for hPa. Exclude −9999, −8888 and invalid wind directions or speeds. Used levels had blank PFLAG. No climatological limits were checked. Eastward wind is $u=-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$ in m/s with direction $\theta$ clockwise from north. Require 30 and 50 hPa in the same report. Prefer observed 40 hPa, otherwise interpolate between the nearest bracketing levels in log pressure. Average equally within days, then equally across days, requiring at least 10 days per month without imputation.
- For alert month $t$ from 1990-04 to 2025-11, require completeness from $t-3$ to $t+1$ and $u_{40,t}>0$. Also compute a sample without the following-month requirement. Require at least 5 stations per month. A strict majority raises an alarm and a tie does not. The primary sample has 204 months and 2595 station-months. The wider sample has 208 months and 2702 station-months.
- Use the previous oriented station coordinates $x=(u_{30,t},u_{50,t},-u_{40,t},(u_{40,t-3}-u_{40,t})/3)$. At the precision of the table use the integer scale $s=3\cdot10^{10}$. Below $x,y$ denote scaled points. Each set requires all four thresholds to be met. A station votes once if any set fires. Thresholds are common to all station-months.

**Why the endpoint is computable.** For each set take the collection $S$ of target points covered even at the worst perturbation. Empty collections can be dropped. Use $a_j=\min_{x\in S}x_j$ for its anchor. Under independent perturbations of radius $r$ per coordinate use actual thresholds $a/s-r\mathbf 1$. These are the tightest thresholds keeping these points. Moving all target points down and all controls up together is least favorable. With open intervals the finite set permits simultaneous movement arbitrarily close to the boundary. Thus we need only enumerate collections $A$ of anchors winning strict majorities in both target months.

Let $\operatorname{ord}_k$ take the $k$-th smallest entry, keeping ties with their multiplicity. Control month $m$ has $n_m$ stations. The integer gap of this solution is

$$
G(A)=\min_m\operatorname{ord}_{\lfloor n_m/2\rfloor+1}
\left\{ \min_{a\in A}\max_j(a_j-y_j)\ \middle|\ y\text{ in }m \right\}.
$$

Under closed perturbations a control station can fire whenever its cost is at most $2sr$. For an optimal gap $G>0$ the largest open radius is $G/(2s)$ m/s and including the endpoint fails. Set $G=0$ if separation fails even without perturbations. For a bounded number of sets, intersect suffixes in the target coordinates one axis at a time to get every possible single-set coverage. Use the optimum for fewer sets as a lower bound. If a single set cannot beat this bound, adding sets can only make controls fire more easily. Also prune if even an upper bound on remaining votes falls short of the required target counts.

With no limit one anchor per selected point suffices. At trial gap $d$, start with all target points allowed. If a control month has a majority, take just enough firing stations for that majority. Branch on making one of them silent by removing all target points that would trigger it at gap $d$. A branch fails if either target lacks enough votes. Use this decision procedure in binary search.

**Separate audit.** Parse the station table with fractions, substitute every witness directly, check target voting and each control month, and recompute the minimum gap. Then retain only a subset of control months to show impossibility at the claimed endpoint.

- For unlimited sets use the earlier dynamic program to impose the silent-station requirement month by month. If the optimum is the same, this exclusion also covers fewer sets.
- With fewer sets and a strictly lower optimum, start with all target points and repeatedly peel off those attaining a minimum on one coordinate. This can reach every threshold set. Whenever a point that should be excluded remains, some coordinate minimum is below its threshold. Remove sets already causing an alarm by themselves. Among sets triggering identical controls keep maximal target coverages. Link pairs of sets still compatible on controls. Any solution with three sets must form a triangle. Check the joint votes for vertices, edges or triangles as appropriate. Pairwise compatibility alone does not suffice for a triple.

## Evidence

**Are the historical targets easy to separate at matched complexity?** The primary sample is below. Exceeding means a strictly higher limit than that of the historical pair at the same complexity. With two and three sets its limits are 0.1051253922 and 0.16806981925 m/s respectively, with no other pair tied in either comparison. One set cannot fit the historical pair, so no radius comparison is made there.

| Maximum sets | Fitted among 136 pairs | Exceeding historical | Fitted among 7 other four-year pairs | Of those, exceeding historical |
|---|---:|---:|---:|---:|
| 1 | 4 | — | 0 | — |
| 2 | 52 | 33 | 3 | 2 |
| 3 | 69 | 48 | 4 | 3 |
| Unlimited | 79 | 56 | 5 | 4 |

- With two sets, 2018 with 2022 and 2020 with 2024 both exceed the historical pair. Three sets add 2016 with 2020. Unlimited sets add 2006 with 2010. Even excluding the two historical months, 24, 37 and 45 of the other 105 pairs exceed the corresponding historical limits.
- A different question is whether a few sets can reach a given pair's own unrestricted limit. Of the 79 separable December pairs, only 4 do so with three sets, all involving 2015-12. The other years are 1994, 1999, 2002 and 2019. Only the pairing with 2002 reaches its limit with two sets. The historical pair stands out for using its full gap with few sets. Its absolute tolerance is unexceptional.

![Left, primary pairs still separable at a common closed radius. Right, upper limits for open radii four years apart, with a star for the historical targets.](../files/qbo-threshold-placebos/wind.png)

**Following-month missingness.** Without requiring the following month the fitted counts from one to unlimited sets are 4, 48, 68 and 79. Both positive historical limits remain unchanged. Among the 7 other matched pairs, 1 exceeds the historical limit with two sets, 2 with three, and 5 with unlimited sets. Again 4 pairs reach their unrestricted limit with three sets, all involving 2015-12. The pairing with 1999 is replaced by that with 2016.

For 2018-12 and 2022-12 the 13 and 25 target stations stay unchanged, yet the two-set limit goes from 0.1388996826 m/s to complete infeasibility. Applying the initial witness to the wider sample adds only one false alarm, 2013-09. Station IDM00096237 had 27 valid days that month and only 5 the following month. The original witness goes from 4/8 to 5/9, a tie becoming a majority. Adding only this station-month to the primary sample makes even a refitted two-set rule infeasible. Dropping only this station-month from the wider sample restores the original limit after refitting. Both interventions keep every other station-month. Three sets can separate this pair in both samples.

**Reproduction scope.** Across 136 pairs per sample and two single-station changes, there are 1096 optima. I checked 408 positive-gap witnesses and all upper bounds, using dynamic programming for 274, the unrestricted exclusion directly for 352, and a separate bounded-set check for 470. The unlimited results agree with every December comparison in the previous study. An early bounded search branching on silent stations timed out. All 113 results it returned before stopping agree. I also enumerated 111673 partitions of required votes in 207 synthetic cases, including ties, coincident points and examples needing one through four sets. Of these 140 are separable. All four complexity levels agree on every optimum.

- `solve.cpp` performs the search and `batch.py` produces `endpoints.csv` and `anchors.csv`. `boxes=0` means unlimited and `gap` is the integer gap. Each integer of `witness` represents one set. Read the earlier month from the low bits and then the later month, sorting stations by code within each. `blockers` gives sufficient control months for endpoint exclusion, without requiring minimality. `work` counts total nodes visited for unlimited sets or cumulative gap evaluations for bounded sets.
- `counts.csv` summarizes subsets. `above` uses numerical comparison, so with one set it just counts feasible pairs. `special.csv` lists pairs four years apart or reaching the unrestricted limit with three sets, including infeasible four-year pairs. `switch.csv` covers the two samples and single-station additions or removals. `shift` is the adverse relative displacement of controls against targets in lattice units.
- `audit.py` separately excludes the endpoints and summarizes them in `checked.csv`. `toy.py` produces `toy.csv` and `figure.py` produces `wind.png`. `claim.json` tests only majority changes with other votes fixed, detecting 9/9 automatic and manual mutations.

Keep the sibling attachment directories from the cited studies. Python 3.12.3, G++ 16.1.0, Pillow 10.2.0 and Matplotlib fonts for plotting. Repeating with `-march=native` and with the flags below produced 7 byte-identical tables and an identical figure.

```sh
g++ -std=c++17 -O3 solve.cpp -o solve
python -B batch.py ../qbo-transfer-test ./solve out
python -B toy.py ./solve out
python -B audit.py ../qbo-transfer-test out out
python -B figure.py out wind.png
```

## Uncertainties

Station eligibility and coordinate directions are fixed within each sample, with thresholds chosen separately for each pair. Independent worst-case perturbations do not represent an actual distribution of measurement error. I did not redo quality control on the soundings. Pairs share observations and eligibility may use future information. These counts do not estimate probabilities or forecast skill or establish a disruption mechanism. The station switch shows one sufficient change without claiming it is the unique cause. I did not assess wave decomposition, momentum budgets or representativeness across the equatorial belt.

## Open problems

With fixed thresholds chosen in advance and no reliance on the following month, which patterns of missing stations still guarantee that a majority decision cannot flip?
