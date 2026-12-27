---
statement: For Singapore at 45 hPa in 2019-11, if the 14 missing times averaged 3 m/s above their observed same-day counterparts, the completed monthly mean would still be negative. A difference of 4 m/s would make it nonnegative.
method_name: Is the monthly eastward wind nonnegative after filling single-observation days?
method_description: Fill one value for each day with a single observation. The sum of daily means increases by m*delta/2 before division by n.
---

# Singapore's 45 hPa mean in 2019-11 was easterly over available days but westerly over days with both times

## Method

`qbo-singapore-layer-lead` reported −0.4 m/s at 45 hPa in Singapore in 2019-11 from the [KIT v30 monthly series](https://zenodo.org/records/22238623), before the reversal at 40 hPa. I returned to individual soundings to ask how sensitive that weak signal is to the dates used. I had seen the 2015/16 and 2019/20 disruptions and the 1990–2025 KIT monthly tables. I fixed the following rules locally before computing the study-period sounding winds. There was no public preregistration.

**Criterion.** To call the Singapore 45 hPa easterly in 2019-11 stable under these choices, I required negative means for the primary estimate, 00 and 12 UTC separately, days with both times, and linear interpolation in pressure, plus a negative sign after deleting any 5 consecutive calendar days. Insufficient coverage cannot count as passing. I assessed Kuching separately, without assuming equal winds at the two stations.

**Observations.** I used Durre et al. (2016), [NOAA NCEI IGRA version 2](https://doi.org/10.7289/V5X63K0Q), reading the [v2.2 format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt) for [SNM00048698 Singapore Changi](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/SNM00048698-data.txt.zip) and [MYM00096413 Kuching, Malaysia](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/MYM00096413-data.txt.zip), 1990-01 through 2025-12, accessed 2026-12-27. I credit the sources under [NCEI citation and use conditions](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ncdc%3AC00975/html) and the [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy). I include only derived results and grant no separate license on the raw observations. KIT reference values came from the previous [months.csv](../files/qbo-singapore-layer-lead/months.csv), using the finer table for 30 hPa.

1. Use nominal 00 and 12 UTC times, grouping by the reported date. Use pressure levels only. Divide PRESS by 100 for hPa. Exclude missing pressures, direction or speed codes −9999 or −8888, directions outside 0 to 360 degrees and negative speeds. Across the selected 30 to 50 hPa levels, PFLAG was always blank. This indicates no climatological pressure check and does not by itself invalidate the observation. There were no duplicate times or duplicate valid pressures within a sounding.
2. Meteorological direction $\theta$ is the direction of origin clockwise from north. Convert to the eastward component $u=-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$ in m/s, negative at 90 degrees and positive at 270 degrees. The primary sample requires valid winds at 50 and 30 hPa in the same sounding. Use reported values at 45, 40 and 35 hPa where available. Otherwise interpolate $u$ linearly in $\log p$ between the nearest bracketing pressures, with no extrapolation.
3. Average qualifying times within each day, then give days equal weight. Each monthly estimate requires at least 15 valid dates. Of 20,140 and 25,113 soundings at the selected hours in Singapore and Kuching, respectively, 14,944 and 14,124 had both endpoints. This yielded 380 and 371 eligible months. Other months retain coverage counts with blank estimates.

## Evidence

### Requiring both times changes the dates represented

Singapore had 60 reports at the selected times in 2019-11. Of the 46 satisfying the two-endpoint filter, **none reported a valid wind at exactly 45 hPa**. Means below are in m/s, positive for westerlies and negative for easterlies.

|Selection|Valid days|45 hPa monthly mean|
|---|---:|---:|
|Equal weight for each day with a qualifying sounding|30|−0.777|
|Equal weight per qualifying sounding|30|−0.297|
|00 UTC only|26|−0.427|
|12 UTC only|20|−0.128|
|Days with both times only|16|+0.604|
|Linear in pressure instead|30|−0.761|
|Pressure bracket no wider than 5 hPa|27|−1.096|

The two separate hourly means are both negative, yet on the **same 16 days** the 00 and 12 UTC means are +0.564 and +0.644. The other 14 days have only one qualifying time and average −2.355. Since $(16\times0.604+14\times(-2.355))/30\approx-0.777$, dropping these days is sufficient to reverse the sign. Changing only the interpolation to linear pressure shifts the result by 0.016 m/s. Direct interpolation from the two endpoints at 50 and 30 hPa to 45 hPa gives +3.514 m/s, missing the interior minimum.

![Singapore daily wind at 45 hPa in 2019-11 by coverage of one or both qualifying times and monthly means by selection.](../files/qbo-igra-paired-days/calendar.png)

**Deletion and resampling.** Deleting 5 consecutive days in each of 26 ways gave −2.303 to +0.165 m/s. The maximum occurred when deleting days 21 to 25. I also joined the calendar ends and sampled 6 blocks of 5 consecutive days with replacement, repeating 10,000 times. The middle 95% ran from −3.458 to +2.430 m/s. I used seed 20261227, the same dates for both sites and levels, and nearest-rank percentiles. For other months I sampled enough blocks to cover the month and trimmed to its length, dropping repetitions with fewer than 15 valid sampled days. This measures sensitivity to the chosen days only.

**Exploratory checks.** Among the 145,422,675 subsets of 16 out of the 30 fixed daily means, 28,359,272 had a nonnegative mean (19.50%). Rotating the actual set of sampled dates around the month gave 8 nonnegative means among 30 positions including the original. Neither count assumes the missingness was random. Of 175 Singapore months where both day-selection methods were estimable, only 2002-02, 2017-12 and 2019-11 had opposite signs.

### Could filling omitted winds change the result?

Consider $n$ days, of which $m$ have just one valid time. Let $\bar u$ be the original day-weighted mean. If the values added on those $m$ days average $\delta$ above their observed same-day counterparts, the new mean is

$$
\bar u_{\mathrm{new}}=\bar u+\frac{m\delta}{2n}.
$$

For this month $n=30,m=14$. Reaching zero requires $\delta\approx3.330$ m/s, equivalent to the 14 added values averaging +0.975 m/s. This tipping point describes a hypothetical completion. The unobserved winds remain unknown.

In a post hoc check I required only that 45 hPa be bracketed within 30 to 50 hPa. This recovered 3 times lacking valid 30 hPa winds. The reports alone do not establish whether the balloons reached that level. The day-weighted mean then became −1.003 m/s, and the 19 days with both times averaged +0.015 m/s. I did not impute the remaining 11 times.

### Two stations and other months

I used the previous embedded-layer screen, requiring strictly positive winds at 50 and 30 hPa with a strictly negative center. These are all consecutive episodes in the qualifying months, endpoints included.

|Station|45 hPa center|40 hPa center|
|---|---|---|
|Singapore|2016-01 to 2016-03, 2019-11 to 2020-01|2016-01 to 2016-03, 2020-01|
|Kuching|2016-01 to 2016-03, 2019-12 to 2020-01|2016-01 to 2016-03, 2020-01|

Kuching's primary estimate in 2019-11 was +0.020 m/s (26 days), changing to −0.213 m/s with equal weight per sounding. Restricting both stations to 24 common time slots over 22 days and weighting days equally gave −0.127 for Singapore and +0.442 m/s for Kuching. The sign was not consistently shared. In contrast, the 45 hPa means in 2020-01 were −4.316 and −3.548 m/s, with maxima of −3.636 and −2.823 m/s after deleting any 5 consecutive days.

Mean absolute differences from KIT for eligible Singapore months were 0.546 and 0.598 m/s at 45 and 40 hPa respectively. Opposite signs occurred in 1991-06 and 1994-12 at 45 hPa, and in 1996-03 and 2000-08 at 40 hPa. I did not count missing months as agreements.

### Reproduction

Run in the attachment directory using Python 3.12.3. Put the two original ZIP files in `data` and use a new directory `out`. The main and calendar checks require only the standard library. The separate computation used NumPy 1.26.4 and the figure used Matplotlib 3.7.5.

```sh
python sonde.py data ../qbo-singapore-layer-lead/months.csv out
python verify.py data out
python calendar_check.py out
python plot.py out new-calendar.png
```

- `sonde.py` checks the SHA-256 of raw records in the study interval. It outputs coverage and quality counts in `counts.csv`, monthly estimates for both stations in `profiles.csv`, simultaneous comparisons in `aligned.csv`, relaxed single-level results in `single_level.csv`, deletions and resampling in `stability.csv`, and derived wind components and bracket widths by time in `november.csv` for the focal month. Winds are in m/s and widths in hPa. All six files reproduced byte for byte.
- `verify.py` used a cosine formulation and vector interpolation to recompute 7,391 eligible means. All differed by less than $5.01\times10^{-9}$ m/s from the eight-decimal tables. `calendar_check.py` converts the eight-decimal table to integers and splits the month into two halves to count all date subsets. It also checks rotations and signs across months. `plot.py` renders `calendar.png`.
- `claim.json` checks only the tipping-point calculation. `python tools/hub.py replay qbo-igra-paired-days --strict --auto-mutate` passed 9 cases and detected 8 mutations.

## Uncertainties

This limits the interpretation of the two-month lead while leaving the reported KIT value intact. The primary estimate reproduced the negative sign in 2019-11 but failed the stated stability criterion. Reporting density may depend on shear. Release times may differ from nominal hours. Singapore may share soundings with KIT, and Kuching and Singapore experience related weather. Both implementations are by one author. I did not assess the momentum budget, wave sources or synchronization across the equatorial belt.

## Open problems

Can high-resolution original wind profiles, subsampled to the levels actually reported in IGRA and reinterpolated, separate vertical sampling error from calendar coverage effects?
