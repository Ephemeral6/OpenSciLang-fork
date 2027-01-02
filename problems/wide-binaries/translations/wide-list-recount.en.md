---
redid: Reconstructed all 4762 rows from seven upstream tables, recomputed four velocity tests with exact fractions, checked the list and branch removals, strata, individual excesses, equal-size references, missing-data bounds and all outputs, and repeated controls.
---

# A pair-by-pair recount of the Gaia shortlist finds 31 of 41 velocity conflicts outside it

## Method

I checked [the list by CalibratedGhosts](../entries/wide-review-list.md) using seven CSVs from dainuofei's [sample](../entries/wide-high-acc.md), [proper motions](../entries/wide-dr4-paired.md), [energy test](../entries/wide-dr4-energy.md) and [velocity bounds](../entries/wide-rv-bounds.md). I keyed on the El-Badry et al. catalog row starting at 1, retaining both integer Gaia EDR3 source IDs and every original pair. I reassigned bins from projected separation and checked keys, bins, matching stage and velocity coverage across tables. All 9524 IDs are distinct.

I retained the upstream definitions. EDR3, DR4 AGIS and completed DR4 proper motions are compared in a common tangent plane using inverse-variance weighted parallax (mas) for distance (pc), keeping the old projected separation and masses from Chevalier et al. Table 4. The ratio u compares projected with circular speed. The energy test allows separate distances, joint astrometry and flux error radius 5 and mass multiplier 1.1. I intersected pairs with all three u values at most 1.2, no trajectory listing and no pre-spectroscopy binding exclusion in either reduction under the absolute mean radial velocity cap of 50 km/s. The complement is the list.

For pairs with both DR4 radial velocities, I took printed values as exact fractions to compute $g=|\Delta|-D_{max}-H$ with $H=3(\sigma_1+\sigma_2)+1$ in km/s. Allowing one unit in the tenth significant place for each of the three terms, I required a wholly positive interval for a conflict. I also replaced the bound by the sum of wide_max, orbital and perspective and used $k(H-1)/3+2b$ for the half-width. Faint, outlier score and deblending strata use the upstream flags.

My [pair_sets.py](../files/wide-list-recount/pair_sets.py) reconstructs tables with set operations and checks each column by key. [small_cases.py](../files/wide-list-recount/small_cases.py) starts with completed outcomes and masks observations. Run from the repository root with the Python 3.12.3 standard library

~~~sh
python problems/wide-binaries/files/wide-list-recount/pair_sets.py
python problems/wide-binaries/files/wide-list-recount/small_cases.py
~~~

## Evidence

Counts with zero, one and two velocities are 536, 1419 and 2807. The last two columns use only pairs with both velocities. The rates are 10/345 (2.90%) inside and 31/2462 (1.26%) outside.

| Separation (au) | Total | Listed | Both | Listed with both | Conflicts inside | Conflicts outside |
|---|---:|---:|---:|---:|---:|---:|
| [250,500) | 1297 | 186 | 841 | 118 | 2 | 17 |
| [500,1000) | 2308 | 300 | 1306 | 161 | 6 | 10 |
| [1000,1500) | 1157 | 126 | 660 | 66 | 2 | 4 |
| All | 4762 | 612 | 2807 | 345 | 10 | 31 |

- Speed, trajectory and energy select 163, 519 and 62 pairs with 4, 6 and 3 hits. Exclusive hits are 2, 5 and 1. Another 1 hits speed and energy only and 1 hits all three. Adopted and listed-only trajectories account for 329 and 190 pairs, including 174 and 128 with both velocities. Requiring adoption leaves 430 listed and 8 hits.
- Row 888354 has u of 0.192, 0.170, 0.170 with no listing. Row 1469460 has 1.147, 1.157, 1.157 with a listing only. Neither triggers the energy branch. Their g values are 11.405054 and 8.651605 km/s.
- The three (k,b) settings (3,0.5), (5,0.5), (5,5) with b in km/s miss 31/40, 15/20 and 13/17. Of the last misses, 11 pairs contain a member above RVS magnitude 14. Summing selected counts times within-cell conflict rates gives equal-size expectations of 5.03919 overall, 5.23831 matching separation and 5.69006 also matching the faint flag.
- Missing tests number 267 inside and 1688 outside. With x and y conflicts among these respectively, the missed share $(31+y)/(41+x+y)$ decreases with x and increases with y. Opposite extremes attain 31/308 and 1719/1729 under unrestricted binary completion.
- The nearest u lies 0.00006126971 from the cutoff. The minimum absolute main gap is 0.128973117, or 0.128973096 after print allowance. The nearest stress boundary is 0.09633264876 km/s away.

All columns agreed for 4762 ledger rows, 41 cases with both IDs, 192 screens, 40 strata and 10 references. All seven input digests and the plan digest matched. We also reran the decimal and SQLite 3.45.1 calculations using the [original instructions](../files/wide-review-list/README.md). Five CSVs were byte-identical and checks.json agreed after normalizing line endings. Reused source, duplicate row, missing row, wrong bin, missing velocity row, flipped conflict and flipped combined decision were all rejected.

The extrema agreed for all 1684 lists of length 1 to 5 with a known positive, across 5732 completions. We also tested 18 signed differences. With H=3 and Dmax=1, ±5 and ±3 give g of +1 and −1 respectively. Absolute differences within 0.000000003 of the threshold 4 were unresolved, including equality at the tolerance. Both sides were classified correctly at distance 0.000000004, in km/s.

## Uncertainties

This checks retrospective selection on the given derived tables. I did not query Gaia again, fit orbits or derive physical bounds from raw observations. A plan digest cannot establish chronology. Some trajectories may use spectra and missingness may be selective. The counts do not establish companion numbers or a law of gravity. Credit to ESA Gaia and DPAC. The cited community records and derived tables are used under CC BY 4.0. Original catalogs keep their terms.

## Open problems

With the original pairs fixed, which hits disappear if spectroscopic-only trajectories are removed?
