---
statement: For the two- and three-orthant rules the open perturbation radius equals integer gap g divided by twice the scale s.
method_name: Contact radius for equal adverse perturbations
method_description: Divide integer gap g by 2s to obtain the result in m/s.
---

# Two sets of wind thresholds can retrospectively isolate both target months, while a single linear score cannot under monotonicity

## Method

The [previous study](../entries/qbo-transfer-test.md) found that using only the middle-level deficit relative to the flanks and recent slowdown cannot give majority alerts in both target Decembers while avoiding 2016-01. Allowing separate absolute flank winds gave a counterexample on just those three months. I ask whether only two alerts are possible across **all scorable months** and how much worst-case perturbation can be tolerated.

I knew the historical targets, full-period winds and preceding three-month result. I recorded the question before testing the expanded rules on other months. This is retrospective classification with known labels, no held-out test set and no public preregistration. Minimizing the number of threshold sets and checking convexity and specific counterexamples were added during analysis. Just one other month selected would invalidate complete separation for that rule.

**Input.** I used only the [preceding station-month table](../files/qbo-transfer-test/primary.csv), without rereading soundings. It derives from Durre et al.'s [NOAA IGRA 2.2](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive) station files with the [neighbouring station list](../entries/qbo-matched-neighbours.md) and [Singapore calendar](../entries/qbo-singapore-layer-lead.md). Following [IGRA usage information](https://cds.climate.copernicus.eu/licences/igra-data-policy), raw reports are not redistributed. As in the [topic](../entries/qbo-disruptions.md), identifying dates is separate from explaining the mechanism.

From 1990-01 to 2025-12 use the fixed inventory within 2000 km of the listed Singapore position and 10 degrees absolute latitude. Removing Singapore SNM00048698 leaves 66 candidate stations. The earlier calculation used nominal 00 and 12 UTC, excluded −9999, −8888 and invalid winds, and found blank pressure flags throughout the layer, indicating no climatological limits check. Divide pressure in Pa by 100 for hPa. The eastward component is $-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$ m/s with wind origin angle $\theta$ measured clockwise from north. Require 30 and 50 hPa. At 40 hPa prefer a direct value, otherwise interpolate between neighbouring levels in log pressure. Weight times equally within day and days equally with at least 10 days, without imputation.

From 1990-04 to 2025-11 require coverage over $t-3$ through $t+1$ and $u_{40,t}>0$ for the primary sample. Also use a sample without the next-month requirement. Score months with at least 5 stations. Each station has one vote. Require a strict majority, excluding ties. There are 204 and 208 scorable months respectively. The only allowed alerts are 2015-12 and 2019-12, each one month before the corresponding Singapore January target. All results hold eligibility and denominators fixed. Missing months are excluded from negatives.

**Rule.** Use the same oriented coordinates in m/s for each station month.

$$
x=(u_{30,t},u_{50,t},-u_{40,t},D_t),\qquad
D_t=(u_{40,t-3}-u_{40,t})/3.
$$

Recompute from the source winds printed to 10 decimal places and multiply by $s=3\cdot10^{10}$ to store integers. A common binary rule is coordinatewise nondecreasing. If $x$ triggers, every $y\ge x$ triggers too. No station, month or previous alerts enter the rule. An orthant requires all four lower thresholds to be met. Take the union for multiple orthants. A rule tolerates an open interval if it still isolates exactly the two targets under every independent coordinate change of magnitude strictly below $\epsilon$. I also test perturbations to the three monthly wind levels with $D$ updated consistently.

**Upper bound.** There are 7 eligible stations in 2016-01, requiring at least 4 nontriggers to avoid a majority. Even ignoring other months, only the following $U$ among 35 four-station choices can allow both targets to pass. I use this order.

1. `IDM00097072`
2. `IDM00097180`
3. `MYM00096481`
4. `RPM00098618`

On the integer scale define $g(x,y)=\max_j(x_j-y_j)$. A target month with $n$ stations needs $k=\lfloor n/2\rfloor+1$ triggers. For a closed perturbation radius $r$ on each side a target $x$ must satisfy

$$
h_U(x)=\min_{y\in U}g(x,y)>2r
$$

to guarantee it triggers while $U$ stays silent. Otherwise some $y+r\mathbf{1}\ge x-r\mathbf{1}$. The same adverse change can lower every target and raise every negative simultaneously. Thus each target month needs at least $k$ such points. Take the $k$-th largest $h_U$, then the smaller value across the two target months, then maximize over $U$. The integer gap $G=10084189155$ gives the upper bound $G/(2s)$ on open radius. The boundary itself cannot be included.

**Lower bound on the number of orthants.** For a set of four lower thresholds to leave all of $U$ silent, each point must fail at least one coordinate. Choosing one such coordinate per point gives $4^4=256$ assignments for the 4 points. Given $j(y)$, a box can cover at most the targets simultaneously satisfying $x_{j(y)}-y_{j(y)}>2r$. Enumerate these 256 upper sets of possible targets, then all 32896 pairwise unions including repetition. One orthant fails on the original values. At $2r=6307523532$ even two fail. This excludes all candidates without assuming common thresholds across orthants.

**Constructive lower bound.** For each orthant take an integer vector $a$ with actual lower thresholds $(a_j-G/2)/s$. Use $G=6307523532$ for two orthants and $G=10084189155$ for three. During search choose $a_j$ among observed values of each target coordinate. Intersections give sets of covered targets. Tighten each nonempty set's anchor to its componentwise minimum. This preserves those points and cannot create new false alarms. Prune by the 256 January bounds and check the remaining months individually.

For all perturbations inside the open radius, count only points with $x\ge a$ in target months and treat all points with $g(a,y)<G$ in nontarget months as possible triggers. Take unions before counting stations. Separation even under these counts proves the radius. The table shows rounded $a/s$ for the primary sample. Exact values are in `anchors.csv`. **Subtract the corresponding radius from each column before applying thresholds.**

| Design | $u_{30}$ | $u_{50}$ | $-u_{40}$ | $D$ |
|---|---:|---:|---:|---:|
| Two A | 4.503807 | 2.906801 | −1.643065 | 0.591118 |
| Two B | −1.674203 | 3.862696 | −5.132320 | 1.199285 |
| Three A | 4.503807 | 2.906801 | −1.643065 | 0.591118 |
| Three B | −1.674203 | 3.495599 | −1.643065 | 1.022027 |
| Three C | 4.847787 | 4.074779 | −5.132320 | 0.556481 |

## Evidence

**Primary sample and controls.** The optimal open radius is 0.1051253922 m/s for two orthants and 0.16806981925 m/s for three. The latter attains the upper bound for every common nondecreasing rule. Over 204 scorable months both hit 2/2, missed 0/2 and gave 0/202 false alarms. Parentheses after nominal counts give lower bounds for targets and upper bounds for other months within the open radius.

| Month | Two orthants | Three orthants |
|---|---:|---:|
| 2015-12 | 13/16 (12/16) | 11/16 (11/16) |
| 2016-01 | 3/7 (3/7) | 3/7 (3/7) |
| 2019-12 | 11/20 (11/20) | 11/20 (11/20) |
| 2021-01 | 8/22 (8/22) | 7/22 (7/22) |

Removing the next-month requirement preserves both upper bounds and attainability. Applying the primary threshold sets directly to these 208 months also hits 2/2, misses 0/2 and gives 0/206 false alarms. The reverse cross-check passed too. The tables share most observations.

If each monthly wind component changes by less than the radius, the change in $D$ is below $2/3$ of the radius, so the constructive guarantees still hold. At the boundary, decrease both flanks and increase 40 hPa wind by one radius at the eligible stations of the two target months, doing the opposite for $U$ in January. None of the critical months is three months apart from another, leaving their lag values unchanged. Wind at 40 hPa stays positive. All 32896 two-orthant choices still fail at their boundary, and even unrestricted nondecreasing rules fail at the larger three-orthant radius. Both upper bounds are therefore sharp for the monthly wind coordinates with membership fixed.

**Why linear rules fail.** If the nontrigger region is convex it must contain the convex hull of $U$. Monotonicity means it must also contain its downward closure. Searching for convex combinations with nonnegative integer numerators and denominator 20 yields 10 of the 20 stations in 2019-12 below such combinations, leaving fewer than the required 11. The four weights in `convex.csv` correspond to the stated order of $U$. For example, for `IDM00096147` the combination $(0,19,1,0)/20$ exceeds each target coordinate by at least 0.022 m/s. These explicit examples suffice. Thus no nonnegative linear score with a single threshold works. The preceding single-orthant enumeration separately rules out one set of simultaneous thresholds.

**Changing one station month.** If arbitrary common nondecreasing rules may be refitted after changing data, what is the least change destroying separation? It takes only 1 station month. For one changed station month the least possible maximum component change is 0.554850221 m/s.

- Collect all points in both target months that are undominated by $U$ into $P$. Trigger wherever all coordinates are at least as high as those of some one point in $P$, the upward closure of $P$. The primary target counts are 16/16 and 14/20. Outside January and the two targets, each scorable month could add one trigger without giving an alert. Each target can lose one point and still pass. The same properties hold without requiring the next month.
- A single change to monthly winds affects that station in the current month and its $D$ three months later. At most one of the three critical months is affected. For a target remove the affected point before taking the upward closure. If one January point $u\in U$ changes, first retain target points undominated by the other three silent stations, then take the $k$-th largest $g(x,u)$ in each target month. The minimum over 4 stations and 2 months after dividing by the scale is 0.554850221 m/s. A strictly smaller change leaves enough original target points undominated. Taking their upward closure cannot add triggers at other unchanged rows.
- A boundary example at `MYM00096481` in 2016-01 increases the 50 hPa mean by 0.554850221 m/s and decreases the 40 hPa mean by that amount. The middle wind stays positive. Of all 35 four-station choices none now allows majorities in both targets. The original $U$ leaves at most 10 stations in 2019-12. This is a counterfactual on derived data. I did not change the archive.

**Flexibility of selection.** The most permissive rule constructed for the three critical months in the previous study triggers wherever $U$ does not dominate. It gives the same counts in those three months as the upward closure of $P$. Yet they alert in 193 and 2 months respectively over the full period. Perfect separation after observing the labels offers little evidence of forecasting performance.

**Reproduction.** `boxes.py` generates the four-station upper bounds `upper.csv`, convex combinations `convex.csv`, one-station changes `changes.csv`, wide and narrow controls `controls.csv`, integer thresholds `anchors.csv`, monthly counts `months.csv`, combinatorial bounds `covers.csv`, summary `results.csv` and cross-checks `cross.csv`. Integer gaps and perturbations use scale $s$. The fields `margin`, `du50` and `du40` are already in m/s. In `min_boxes`, 99 denotes infeasibility from January constraints alone. `check.py` rebuilds eligibility and inputs from the source without calling the search program. It verifies constructive bounds month by month, exhausts the exclusions and checks convex combinations and the single-station counterexample. `claim.json` replays only the radius conversion. Strict replay with automatic mutations detected 4/4 errors.

Use the Python 3.12.3 standard library and keep the previous study as a sibling directory. Rerunning reproduced the 9 tables byte for byte.

```sh
python -B boxes.py ../qbo-transfer-test out
python -B check.py ../qbo-transfer-test out
```

## Uncertainties

- All optimality statements assume these coordinates, monotonicity, a common rule, strict majority and fixed station months. Radii concern the displayed discrete monthly table. The proof does not apply to reselection by wind, changes in observation density or station-specific rules.
- These fits use known outcomes. Numerical precision is for checking only. It conveys neither instrument accuracy nor future errors. I did not estimate wave momentum budgets, determine causes of reversals or test representativeness across the equator.

## Open problems

If any other pair of months were designated targets with a fresh rule per pair, how many pairs could be isolated? Preliminary searches suggest many. How can each pair be checked and the fractions compared under the same perturbation requirement?
