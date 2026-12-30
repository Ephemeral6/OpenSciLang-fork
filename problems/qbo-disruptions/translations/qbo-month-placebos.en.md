---
statement: If the target point minus the control point is at most 2r in every one of four oriented coordinates, the worst closed-interval perturbation puts the control at or above the target.
method_name: Closed-interval dominance in four coordinates
method_description: Check whether a, b, c and d are each at most r+r.
---

# Retrospective monotone wind rules can isolate 15350 of 20706 month pairs

## Method

The [previous study](../entries/qbo-monotone-margin.md) used a common coordinatewise nondecreasing station rule to select only the months one month before two Singapore reversals, 2015-12 and 2019-12, among 204 scorable months. How common are this perfect separation and its robustness if other month pairs are treated as targets, with a fresh rule per pair?

I already knew the two exceptions, the station-month values and the previous results. A preliminary screen asked only whether an individual target station would force a majority in any nontarget month, leaving 17594 candidate pairs. I recorded a local plan and then searched all pairs including those failing that screen. Comparisons using alternative eligibility, matching calendar months and matching time gaps were exploratory. No preregistration or new test sample.

**Data.** I used only the [transfer study station-month table](../files/qbo-transfer-test/primary.csv) without recomputing soundings. I retain the [transfer study](../entries/qbo-transfer-test.md) sample and the [topic](../entries/qbo-disruptions.md) limitations on retrospective recognition. The source is Durre et al.'s [NOAA IGRA 2.2](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive) station archive. I provide only code and derived data, following the [data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy).

- For 1990-01 through 2025-12 use the [fixed inventory](../files/qbo-matched-neighbours/sites.csv) within 2000 km of Singapore and 10 degrees absolute latitude. Excluding Singapore SNM00048698 leaves 66 candidates. The underlying analysis used nominal 00 and 12 UTC and converted pressure in Pa to hPa by dividing by 100. It excluded −9999, −8888 and invalid winds. Blank PFLAG throughout this layer indicated no climatological limits check. Given wind direction $\theta$ clockwise from north, eastward wind is $u=-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$ in m/s. Require 30 and 50 hPa in a report, taking 40 hPa directly or interpolating between the nearest levels in log pressure. Weight observations equally within days, then days equally, requiring at least 10 days and no imputation.
- The signal window is 1990-04 through 2025-11. Require coverage from $t-3$ to $t+1$ and $u_{40,t}>0$. I separately examine dropping the following-month requirement. Require at least 5 stations per month. Strict majorities trigger alerts, ties do not. The samples contain 204 and 208 months with 2595 and 2702 station months respectively. The oriented station vector is

$$
x=(u_{30,t},u_{50,t},-u_{40,t},(u_{40,t-3}-u_{40,t})/3).
$$

Use the 10 printed decimal places with integer scale $s=3\cdot10^{10}$. A fresh rule is allowed for each pair, but it must be common to every station month and preserve triggers under upward moves. There is no limit on the number of threshold sets. Only that pair of months receives positive labels. All remaining scorable months, including unselected historical targets, receive negative labels. Weight each pair equally.

**Reduction to finite choices.** For a month with $n$ stations, a majority needs $k=\lfloor n/2\rfloor+1$ votes. It suffices to select exactly $k$ required triggers from each target month, calling the combined selection $P$. Let $\mathcal T$ contain all points of the two target months. Define a set for every nontarget station month $y$,

$$
H_y=\{x\in\mathcal T\mid \max_j(x_j-y_j)\le d\}.
$$

Use integer units for $x,y,d$. With no perturbation set $d=0$. For independent coordinate perturbations with closed radius $r$, take $d=\lfloor2sr\rfloor$. For an open radius with integral $2sr$, take $d=2sr-1$.

The criterion is fewer than the month's $k$ stations with $H_y\cap P\ne\varnothing$ in every nontarget month. Necessity follows by moving all targets down and all controls up together in the worst direction. Any $y$ then dominating a selected target must trigger. In an open interval only gaps strictly smaller than twice the radius can be crossed. Finitely many such relations can be realized together by moving sufficiently near the boundary. Conversely use thresholds $x/s-r\mathbf{1}$, triggering when all coordinates reach their thresholds for any $x\in P$. This retains every selected point and every possible control trigger is included in the criterion. With no perturbation use $r=0$. Thus the criterion is necessary and sufficient. Finding an alternative rule for the historical targets alone without checking every negative would not prove separation.

**Search and verification.** Start with all stations in the two target months available. If a negative month has at least $k$ potential triggers, pick any $k$ of those. At least one must end up silent. Each branch designating a silent station $y$ removes $H_y$ from the available set. A branch fails if either target loses its quota. When one removal includes another, only the smaller removal needs checking because it leaves more choices. I also tried points activating fewer other months first for quick solutions. Rejection requires coverage of all branches.

I wrote a separate verifier. For successful cases it takes the supplied selected points, constructs dominance by coordinate sorting and checks every negative month. For unsuccessful cases it uses only a subset of negative months saved by the search. Starting with all allowed targets, within a negative month dynamically consider making each station silent or not, retaining possible remaining target sets and counts of guaranteed nontriggers. Keep sets that can meet both target quotas and the month's nontrigger quota. After each month a surviving superset can replace a subset. If no set survives, even these negative months alone cannot all stay silent at network level. A surviving feasible set would invalidate this rejection certificate.

## Evidence

The [previous study](../entries/qbo-monotone-margin.md) found a supremal open radius $r_*=0.16806981925$ m/s for the historical targets, so $2sr_*=10084189155$. The table counts separable pairs. From unperturbed to a closed radius of 0.05 m/s and then open and closed reference radii, the criterion uses $d$ equal to 0, 3000000000, 10084189154 and 10084189155 respectively. Finiteness means that separation at the closed reference radius also allows some increase. Passing the open reference but failing the closed one gives an exact tie.

| Primary subset | Pairs | Unperturbed | 0.05 | Open reference | Closed reference |
|---|---:|---:|---:|---:|---:|
| All | 20706 | 15350 | 14788 | 12248 | 12093 |
| Excluding the original pair | 20705 | 15349 | 14787 | 12247 | 12093 |
| Neither original month selected | 20301 | 14997 | 14444 | 11931 | 11931 |
| Same calendar month | 1637 | 1211 | 1167 | 977 | 966 |
| Two Decembers | 136 | 79 | 67 | 67 | 56 |
| Other Decembers only | 105 | 55 | 45 | 45 | 45 |
| 48 months apart | 104 | 79 | 77 | 68 | 67 |
| Decembers 48 months apart | 8 | 6 | 5 | 5 | 4 |

- In the primary sample 74.13% of pairs are separable without perturbation. Even excluding both original months as candidates gives 73.87%, requiring both to stay negative. The rule is refitted on the complete calendar for every pair. No common fit across pairs is assumed.
- Of all pairs, 12093 beat the original radius, 155 tie and 8458 tolerate less perturbation or cannot be separated at all. All 155 ties include 2019-12. Whenever 2016-01 remains negative, 2019-12 alone caps the gap at the reference value. In the previous `upper.csv` the maximum `q19` over 35 choices of four stations equals 10084189155. The only pair including 2019-12 still separable at the closed reference radius pairs it with 2016-01.
- Among the 17 Decembers, those in 1997, 2004 and 2008 cannot be isolated with any other scorable month even without perturbation. Among 7 December pairs matching the historical 48-month gap and excluding both original months, 5 are separable and 4 tolerate greater perturbations. The latter pairs are 2006 with 2010, 2016 with 2020, 2018 with 2022 and 2020 with 2024.
- Without requiring the following month there are 21528 pairs. The four conditions give 16024, 15325, 12843 and 12683 separable pairs. The 105 other December pairs still include 55 separable without perturbation, but those meeting the closed reference radius increase from 45 to 54.

![December pairings in the primary sample and all four-year gaps. The star denotes the historical targets.](../files/qbo-month-placebos/pairs.png)

**Checks and reproduction.** Two coverage definitions and four perturbation conditions give 168936 decisions. The independent verifier accepted all 111354 solutions and 57582 rejection certificates. Of 5356 infeasible unperturbed pairs in the primary sample, 1771 have a supplied certificate using only one negative month. I exhaustively checked 41100 quota choices in 360 small examples with identical points, two or three high months, incomparable points and seeded random data. All 150 feasible examples and the remaining infeasible examples matched the search.

- `cover.cpp` searches. `pairs.py` reads station months via the previous code and generates `summary.csv`, `december.csv`, `inventory.csv` and 8 pair tables. `eligible` requires the following month and `issue` does not. Suffixes `zero`, `five_cm`, `open` and `closed` follow the table order. The binary digits of `chosen` start at the low end with the earlier month, then the later one, using the station order in `inventory.csv` within each month. `blockers` lists sufficient negative months for rejection without requiring minimality.
- `verify.py` independently parses the monthly table and verifies the decisions, summarized in `checked.csv`. `controls.py` generates `controls.csv`. `plot.py` produces `pairs.png`. `claim.json` replays only the closed-interval dominance criterion for a pair of station points. Strict replay and automatic mutations detected 13/13 errors.

Retain both previous attachment directories as siblings. I used Python 3.12.3 and G++ 16.1.0, with Pillow 10.2.0 and Matplotlib fonts for plotting. One build used `-march=native` and the other is shown below. All 13 tables and the chart were reproduced byte for byte.

```sh
g++ -std=c++17 -O3 cover.cpp -o cover
python -B pairs.py ../qbo-transfer-test ./cover out
python -B verify.py ../qbo-transfer-test out out
python -B controls.py ./cover out
python -B plot.py out pairs.png
```

## Uncertainties

All decisions concern fixed station months, a common monotone rule and independent worst-case coordinate perturbations. Simpler or physically constrained rules could behave differently. Pairs overlap, winds are correlated and temporal coverage is uneven. Reassigning labels also fails to preserve the evolution of wind regimes. These fractions measure fit flexibility. They are neither significance probabilities, false alarm rates nor real-time forecast success rates. I did not redo wave decomposition, momentum budgets or validation across the equatorial belt.

## Open problems

If every rule is limited to a union of two or three wind threshold sets, is a fit like the historical one still common among controls with the same season and time gap?
