# Why does the regular wind cycle high above the equator sometimes break down?

## Background

High above the equator, easterly and westerly winds alternate in bands that usually descend. In 2016 and 2020 an easterly layer split a westerly band in two. Why do some disturbances break the cycle while others only slow the wind?

This cycle is the stratospheric quasi-biennial oscillation (QBO). [Kang and Chun (2021)](https://acp.copernicus.org/articles/21/9839/2021/) found that Rossby waves arriving from the midlatitudes and waves near the equator played different roles as the 2019–2020 disruption unfolded. [Banyard and colleagues (2024)](https://acp.copernicus.org/articles/24/2465/2024/) compared satellite winds, radiosondes and reanalyses. In 65,000 years of simulations from four modeling centers, [Garfinkel and colleagues (2025)](https://doi.org/10.1029/2025jd044438) found that rising greenhouse gases make disruptions more likely, that volcanic eruptions can help trigger them, and that they are most common in late northern winter and early spring. A strong impulse, weaker sustained forcing and the initial state of the wind band could all affect the outcome.

## Goals

Find reproducible differences between disruptions and ordinary descent. Compare disturbance strength, duration and the preceding wind profile to identify signals that distinguish future disruptions from normal cycles. Identifying years in which a warning rule fails is also useful.

## Criteria

Separate three questions. Winds at several levels can locate a reversal in time. Attributing it to particular waves requires a momentum budget. Forecasts can use only information available before the forecast was issued.

Specify event definitions, how to group successive months, lead time and a baseline in advance. Apply the rule to every eligible normal westerly phase. Report hits, misses, false alarms and denominators. Tuning a rule after seeing both disruptions gives a retrospective detection result. Two historical cases cannot establish a general forecast success rate.

## Open problems

1. **Start with three levels.** Read January 1990 through December 2025 from `qbo.dat` below. Find months when the monthly mean zonal wind is positive, negative and positive at 50, 40 and 30 hPa respectively. Positive values denote westerlies blowing eastward. List dates and all three values, then group consecutive months. This screen flags candidates and cannot define a disruption on its own.
2. **Change one rule.** In separate tests, require all three speeds to exceed 2 m/s in magnitude or require the original sign pattern to last at least two months. Do both known events still register? Check the thickness of the reversed layer using 45 and 35 hPa in `singapore.dat`. The two files share station observations and cannot count as independent evidence.
3. **Find controls without a disruption.** Match season, initial westerly strength and vertical wind shear to find similar decelerations without reversal. Compare a baseline using only the previous month's wind with a rule that adds the change over the preceding three months. Hold out whole cycles in turn.
4. **Test the forcing.** Estimate horizontal and vertical wave momentum flux convergence from reanalysis. Compare peak monthly forcing and accumulated forcing over several months. Can they account for the observed deceleration before reversal? Report residuals and unresolved waves.

## Sources

- [Karlsruhe Institute of Technology (KIT) documentation](https://www.atmohub.kit.edu/english/807.php) and [fixed archive v30](https://zenodo.org/records/22238623). The archive is released under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The first three tasks can use its two text tables.
- The online [qbo.dat](https://www.atmohub.kit.edu/data/qbo.dat) and [singapore.dat](https://www.atmohub.kit.edu/data/singapore.dat) are updated over time. Wind values are in units of 0.1 m/s. Papers are cited for context. Specify product versions and licenses for additional satellite or reanalysis data.

## Requirements

Record station, version, dates, pressure levels, unit conversions, quality flags and treatment of missing data. Disclose which anomalous years you have already seen. Retain all eligible periods. AI can prepare time series and recompute metrics. Atmospheric scientists should assess wave separation, momentum budgets and whether one station represents the equatorial belt.
