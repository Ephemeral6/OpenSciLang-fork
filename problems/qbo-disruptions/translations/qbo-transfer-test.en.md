---
statement: If a January station is at least as high in every coordinate as d December stations under one common nondecreasing rule, and a strict majority of the n December stations must trigger, these d dominance relations alone force that January station to trigger exactly when 2d ≥ n.
method_name: Single-station implication of a strict majority
method_description: When twice the dominated count d reaches or exceeds the total n, the remaining stations cannot form a strict majority by themselves.
---

# A majority alert in 2015-12 forces a late alert in 2016-01 for monotone deficit and slowdown rules at neighbouring stations

## Method

The [Singapore monthly study](../entries/qbo-singapore-layer-lead.md) found that the deficit of middle-level wind relative to the flanks signalled a month before both interruptions. Do the same thresholds elicit strict majorities among nearby stations in those two specific months? Following the [topic](../entries/qbo-disruptions.md) distinction between wind reversal, mechanism and prediction, I test monthly signals only.

**Prespecified check.** I knew the two interruptions, the 2010/11 slowdown, the 2021-01 control, the Singapore [KIT v30](https://zenodo.org/records/22238623) series for 1990–2025, the [paired-time comparison](../entries/qbo-igra-paired-days.md) and the [three months at neighbouring stations](../entries/qbo-matched-neighbours.md). Before processing the other station months I fixed thresholds, months, coverage, screening, alternative rules and success criteria locally. There was no public preregistration. The class-wide bounds, perturbations, changes to minimum network size and detailed matched-station comparisons below are post hoc.

Target signal months were 2015-12 and 2019-12, one calendar month before each January target at 40 hPa in Singapore. All other alerts count as mistimed, including one month late. The primary evaluation period was 2015-11 through 2025-11. Both targets had to receive strict majorities with no other alert. A miss, a false alarm or insufficient target coverage would fail this criterion. I also report the full period, without recalibrating thresholds on neighbouring stations.

**Material.** I used the [NOAA IGRA 2.2](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive) [station archives](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/) of Durre et al. following the [format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt). I used local copies obtained on 2026-12-30 (UTC+8) and the saved format description. In line with the [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy), I supply code and derived summaries, without redistributing raw soundings.

I kept the [station inventory](../files/qbo-matched-neighbours/sites.csv). [Station identifiers](https://www.ncei.noaa.gov/pub/data/igra/igra2-station-list.txt) have M at position 3. Record years overlap 2019–2020, absolute latitude is at most 10 degrees and distance from the listed Singapore position is at most 2000 km. The 67 stations include SNM00048698. Singapore is a single-station control and the main network uses the other 66. This inventory conditions on coverage in a later period.

- Use nominal 00 and 12 UTC from 1990-01 to 2025-12, grouping by nominal day. Divide pressure in Pa by 100 for hPa. Within 30 to 50 hPa retain valid nonnegative wind speeds and directions from 0 to 360 degrees. Exclude missing −9999 and quality-removed −8888. Conflicting winds at one pressure or duplicate times would exclude that sounding. Neither occurred. All pressure flags PFLAG in the selected range were blank, indicating no climatological limits check.
- Divide WSPD by 10 for m/s. Given meteorological direction $\theta$ clockwise from north, the eastward component is $u=-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$, positive for westerlies. Require measured winds at both 50 and 30 hPa per sounding. Use measured 40 hPa first, otherwise interpolate components linearly in log pressure between nearest bracketing levels without extrapolation. Average within day then weight days equally with at least 10 days. All three levels use the same sample.
- Require $u_{40,t}>0$ in month $t$ and coverage in all five months from $t-3$ to $t+1$. The following month is used only for retrospective eligibility and outcome checks. Also remove the following-month requirement and test the baseline using current coverage alone. The main window runs from 1990-04 through 2025-11 with common rules across periods. Merge consecutive signals in eligible months into spells while scoring hits by exact month. Runs of observed positive 40 hPa months within a station define westerly segments. Gaps and nonpositive values break them. Exclude entire segments containing designated signal months before counting how many remaining segments with any eligible month give false alarms.
- Use the two strict thresholds calibrated in Singapore through 2015-10 in m/s. The term $D$ scales the three-month slowdown to a one-month change. Equality does not trigger, with a numerical guard of `1e-10` m/s.

$$
B_t=\min(u_{50,t},u_{30,t})-u_{40,t},\qquad D_t=(u_{40,t-3}-u_{40,t})/3,\qquad T_t=B_t+D_t.
$$

The baseline requires $B_t>1.1$, the trend rule $T_t>73/30$. One vote per eligible station, with at least 5 stations to score a month and a strict majority for a network alert. I also used a fixed pool eligible at both targets, still counting only its eligible stations each month.

## Evidence

**Coverage and transfer.** The 67 stations had 1502606 reports, 916230 at the selected hours. Within the selected layers, 846232 rows lacked wind, 236 had wind removed in quality control and 1914016 were valid. There were 248260 soundings with both endpoints, 6584 with exact 40 hPa and 111605 with exact or bracketing span at most 5 hPa. Only 32 stations ever had both endpoints. In the primary analysis 29 external stations had any eligible month.

Of the 66 external stations in 2015-12, 48 lacked current coverage, 1 lacked history and 1 lacked following-month coverage, leaving 16. In 2019-12, 42 lacked coverage and 4 already had nonpositive middle wind, leaving 20. The table counts primary-rule triggers with denominators. The last column counts eligible stations with $u_{50}>0,\ u_{40}<0,\ u_{30}>0$ the next month.

| Month | Baseline | Trend | Local pattern next month |
|---|---:|---:|---:|
| 2010-12 | 0/14 | 1/14 | 0/14 |
| 2015-12 | 7/16 | 8/16 | 8/16 |
| 2016-01 | 7/7 | 7/7 | 6/7 |
| 2019-11 | 5/22 | 9/22 | 1/22 |
| 2019-12 | 11/20 | 13/20 | 13/20 |
| 2021-01 | 5/22 | 9/22 | 0/22 |

- Of 121 months in the primary period, 69 were scorable and 52 lacked coverage. Each method alerted only in 2016-01 and 2019-12, giving 2 spells apiece. Both hit 1/2, missed 1/2 and falsely alerted in 1/67 nontarget months. In the full period 204 of 428 possible months were scorable, with the same two alerts and 1/202 false alarms. Of 19 stations meeting current coverage in 2016-01, 11 already had nonpositive middle wind and 1 more lacked history. The 7/7 rate is conditional on this selection.
- Counting station months instead, there were 132 target slots with 36 eligible. The baseline hit 18/36 and missed 18/36. Trend hit 21/36 and missed 15/36. Primary-period false alarms affected 22/1243 and 32/1243 nontarget station months and 10/121 and 13/121 ordinary westerly segments respectively. In the full period the counts were 35/2646 and 46/2646 station months and 20/300 and 24/300 ordinary segments. Both methods hit 2/2 at the Singapore IGRA control in the full period, with 0/205 false alarms for the baseline and 2/205 for trend (2002-07 and 2021-01).
- If the target is the three-level pattern **locally next month**, 28 of the 2682 eligible external station months in the full period are targets. The baseline hit 21/28, missed 7/28 and had 32/2654 false alarms. Trend hit 22/28, missed 6/28 and had 45/2654 false alarms. A signal late by the common calendar can still precede the local pattern. Station months are dependent.
- Removing the next-month coverage requirement preserved the primary-period alert dates. Full-period coverage rose to 208 months and trend additionally alerted in 2002-07. That month went from 3/4, unscored for falling below 5 stations, to 3/5 and an alert. Using only current data for the baseline gave 217 scorable months with the original two alerts. In the pool of 14 stations eligible at both targets the two December counts were 7/14 and 8/14 for the baseline, 8/14 and 10/14 for trend. Both methods still alerted in 2016-01. The first two trend alerts formed one spell.

**Selection can remove the late alert from the denominator.** The table holds the primary period fixed. Both hit-count denominators are 2 and the denominator for false alarms is scorable months minus 2. Intermediate requires at least one additional valid wind level in each sounding. Narrow requires an exact reading or a span at most 5 hPa for 40 hPa. Paired days require both 00 and 12 UTC to qualify. Endpoints ignores intermediate data and interpolates solely from the two outer levels.

| Rule | Scorable | Baseline hits | Baseline false | Trend hits | Trend false |
|---|---:|---:|---:|---:|---:|
| Main | 69 | 1 | 1 | 1 | 1 |
| Intermediate | 69 | 1 | 1 | 2 | 1 |
| Narrow | 52 | 2 | 0 | 2 | 0 |
| Only 00 | 69 | 0 | 1 | 1 | 1 |
| Only 12 | 50 | 1 | 0 | 2 | 0 |
| At least 15 days | 69 | 1 | 1 | 1 | 1 |
| Paired days | 41 | 1 | 0 | 2 | 0 |
| Endpoints | 62 | 0 | 0 | 0 | 0 |

Narrow retained 12 stations in 2015-12. For those same stations the baseline changed from 6/12 to 8/12 and trend from 6/12 to 7/12. In 2016-01 only 4 remained, at 4/4 for both sampling methods and both scores. Reducing the minimum to 4 then gives 1/55 false alarms for both narrow rules. Interpolating only between the endpoints and averaging with common weights places the middle mean between the two outer means, so $B\le0$. Trend has no such guarantee.

**Can a different threshold avoid a late alert?** Hold the primary sample fixed. Apply a common binary decision rule to $(B,D)$ at every station. Increasing one input while holding the other fixed cannot switch a trigger off. This includes individual thresholds, nonnegative weighting and nonlinear monotone combinations.

If there is no alert in 2016-01, at least 4 of the 7 stations must be silent. Choose any 4 such stations as $U$. Every point at or below any member of $U$ in both coordinates must be silent too. Triggering everywhere else itself gives an admissible monotone rule, so the exact maximum is the number of remaining points. Across all $\binom74=35$ choices, the two Decembers allow at most 6/16 and 9/20, below the required 9 and 11. The set `IDM00097072`, `IDM00097180`, `MYM00096481`, `RPM00098618` attains both maxima together.

![Four silent stations in January 2016 force the shaded December points to be silent](../files/qbo-transfer-test/dominance.png)

A short individual check is also possible. In `forced.csv` order, the 7 January stations are at least as high in both coordinates as 13, 12, 14, 10, 10, 9 and 1 stations respectively in 2015-12. A strict majority that December forces the first 6 January stations to trigger. Even allowing 5 in January cannot achieve a hit that December. Requiring only a hit in 2019-12 forces at least 4 January triggers. Both lower bounds are attainable.

**Perturbations and limits.** For December point $x$ set $h_U(x)=\max_{y\in U}\min_j(y_j-x_j)$. Nonnegative values imply forced silence. For $n$ stations let $k=\lfloor n/2\rfloor+1$. Sort the month's $h_U$ in ascending order, take the $k$-th, then minimize across $U$. This gives about 0.70170 and 0.24147 m/s for the two Decembers. Independent perturbations of at most $\epsilon$ per coordinate change this quantity by at most $2\epsilon$. With eligibility fixed, perturbations of 0.35 and 0.12 m/s respectively still cannot permit a hit in that December while avoiding January. I converted the primary table's 10 decimal places to integers, with $D=T-B$. This bounds score changes. I did not estimate instrument error.

- Without the following-month requirement, 2015-12 has denominator 17 but still a maximum of 6, with both perturbation bounds unchanged. Adding $-u_{40}$ as a third nondecreasing input still gives maxima of 6 and 9.
- Switching to $(u_{30},u_{50},-u_{40},D)$, the same $U$ allows 16/16 and 14/20 December triggers and at most 3 in January. Only this choice out of 35 can hit both Decembers. This post hoc counterexample covers just three months. It does not establish absence of false alarms in other months.

**Independent calculation.** A separate reader split the archived byte streams on report delimiters, used cosine for wind conversion and two-sided base-ten log weights for interpolation. Across 67 stations all day counts, validity and classifications in 28944 primary station months agreed, as did triggers for all variants. The maximum absolute difference between displayed winds and recomputation was below `5.1e-11` m/s. Counts and majority indicators agreed for 6848 network rows. I recomputed attainable counts for two input sets using station bit masks and checked the four cardinal directions and 360 degrees, log midpoint, missing layers, day weighting, equality at cutoffs and missing following month. `claim.json` replays only the single-station implication. For instance if 8 of 16 stations are dominated, the remaining 8 cannot give a strict majority. Strict replay with automatic mutations detected 4/4 errors.

**Attachments.** `profiles.py` parses station archives and constructs monthly means. `transfer.py` applies the rules. `quality.csv` reports coverage, sources and study-period digests. `primary.csv` retains all primary station months, `targets.csv` lists both targets and `flags.csv` lists current baseline or history-supported trend triggers with separate eligibility. `runs.csv` and `segments.csv` give alert spells and primary westerly segments. `pools.csv`, `coverage.csv`, `networks.csv`, `skills.csv` and `stations.csv` cover fixed pools, target availability, monthly networks, rules and station-month summaries. `monotone.py` gives the three-month scores `scores.csv`, silent sets `witnesses.csv`, allowances `reach.csv` and bounds `frontier.csv`. `controls.py` gives minimum station counts `quorum.csv`, matched stations `matched_rules.csv`, individual dominance `forced.csv` and synthetic checks. `validation.csv` records the checks by `crosscheck.py`. `plot.py` produces `dominance.png`.

Keep the previous station study as a sibling of the attachment directory. Put archives such as `SNM00048698-data.txt.zip` in `data`. The earlier `fetch.py` can retrieve them. Live archives can change. The program checks the earlier three-month digests. Compare `selected_sha256` for the whole period too. I used the Python 3.12.3 standard library, adding Pillow 10.2.0 and Matplotlib fonts for plotting. The same archives reproduced the 19 tables and figure byte for byte.

```sh
python -B profiles.py data ../qbo-matched-neighbours monthly
python -B transfer.py monthly ../qbo-matched-neighbours out
python -B monotone.py out out
python -B controls.py monthly out out
python -B crosscheck.py data out out
python -B plot.py out dominance.png
```

## Uncertainties

- Only two historical targets were available and their years were known. I did not check contemporary station release times or delays. Archived monthly inputs do not establish real-time forecast performance. Ties give no alert as planned. Scoring against a fixed calendar penalizes stations with later local reversals.
- Stations and months are dependent. Vertical sampling, station selection and reporting times can alter results. The monotone restriction applies only to a common fixed memoryless rule on the stated coordinates. It does not bind rules with location, season or a pause after an alert.
- I did not decompose waves or calculate momentum budgets. The results cannot identify the cause of the disturbance or reversal across the equatorial belt. Such interpretations need atmospheric expertise.

## Open problems

After adding absolute flank wind levels, can a rule hit both Decembers and avoid false alarms in every other eligible month? If such a retrospective rule exists, how many station months would have to change to destroy this separation?
