---
statement: On one segment affine in log pressure, with one wind curve going from nonnegative to negative and another from negative to nonnegative, the relative length where both are negative equals the positive part of the difference between the zero locations.
method_name: Common negative length for opposite zero crossings
method_description: Subtract the normalized zero locations along the log pressure segment and clip a negative result to zero.
---

# Singapore and 24 stations have negative paired 45 hPa means in 2020-01, with an exception under simultaneous sampling

## Method

The [Singapore three-month study](../entries/qbo-sampling-envelope.md) found stable easterlies at 45 hPa in 2020-01, meaning a negative eastward component. Do nearby stations agree on the same observation dates? I had seen the KIT monthly series for 1990–2025, the 2015/16 and 2019/20 anomalies, the [Singapore and Kuching IGRA comparison](../entries/qbo-igra-paired-days.md) and [high-resolution Singapore results](../entries/qbo-bufr-thinning.md). I recomputed 2019-11 through 2020-01, using IGRA alone for cross-station winds. Units are hPa and m/s.

**Scope and criteria set in advance.** I recorded the design locally before reading neighbouring winds for this analysis, without public preregistration. Using the [NOAA IGRA station list](https://www.ncei.noaa.gov/pub/data/igra/igra2-station-list.txt) and its [format](https://www.ncei.noaa.gov/pub/data/igra/igra2-list-format.txt), take stations with M at position 3 of their identifiers, years of record overlapping 2019–2020, absolute latitude at most 10 degrees and distance at most 2000 km from Singapore's listed position (1.3679, 103.9824). Use great-circle distance on a sphere of radius 6371 km. The 67 stations include Singapore SNM00048698. The primary question is whether both 45 hPa means are negative for every eligible pair in 2020-01. One nonnegative mean in any pair refutes this. I also asked if the result survives any consecutive 5-day omission. Coverage is reported for all sites.

**Sources and selection.** I used Durre et al. (2016), [IGRA version 2](https://doi.org/10.7289/V5X63K0Q), [station archives](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/) in [2.2 format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt). Accessed 2026-12-30 (UTC+8). See the [NCEI use conditions](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ncdc%3AC00975/html) and [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy). I did not establish a common raw redistribution licence. Attachments contain programs, station indexes and derived quantities only.

- A preliminary header scan of the preceding study's [ECMWF monthly archives](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/) matched 14703 messages at 55 stations. I used ecCodes to check level counts in 9581 messages starting with descriptor 309052, including 10 with zero levels. All 184 with more than 300 levels came from Singapore. The maximum elsewhere was 109. I therefore dropped the idea of regional matching under the earlier high-density condition in that archive. This tests coverage for that template and archive only.
- Take IGRA pressure levels at nominal 00 and 12 UTC, accounting for 8228 of 11583 reports. All 37362 observations between 30 and 50 hPa had blank PFLAG, meaning no climatological limits check. Remove missing values, −9999, −8888, directions outside 0–360 degrees and negative speeds. This left 25302 wind values. No −8888 or repeated valid winds at the same pressure within an ascent occurred. Divide pressure in Pa by 100. For direction $\theta$ clockwise from north, use eastward component $u=-(\mathrm{WSPD}/10)\sin(\theta\pi/180)$. Convert before interpolating linearly in log pressure between nearest brackets, using exact values first. No extrapolation.
- Match each comparison station separately with Singapore. Require the same year, month, date and nominal hour, and valid winds at exactly 30 and 50 hPa at both sites. Average shared times equally within each day, then weight valid days equally. Require at least 10 shared days for the monthly comparison as a coverage threshold. Sparser results remain in the tables. Also examine the panel eligible in all three months and subsets within 1000 km or at absolute latitude at most 5 degrees. The fixed panel holds site membership constant. Dates are still matched by pair.
- Stricter versions separately require an additional interior level at both stations, bracket widths at most 5 hPa at both, release times recorded at both, or release times within 90 minutes. Assign `RELTIME` to the date nearest nominal time. The relaxed version needs only an exact value or bracket within 30 to 50 hPa. Also examine 00 only, 12 only, days with both launches, equal launch weights and 40 hPa.
- Hold the primary sample fixed across pressures. For each site's equal-day mean and means after removing every consecutive 5-calendar-day window within the month, partition at the union of actual knots. On each log-pressure segment solve for simultaneous strict negativity of all affine functions and then intersect across station pairs. Negative regions need not start from the same side, so endpoint maxima alone do not suffice.

## Evidence

**Pairwise matching.** Columns count station pairs. Singapore receives each partner's shared time slots, so its mean can also differ by partner. Joint negativity requires both means in the same pair to be strictly negative. The final column additionally requires this after every window omission.

| Month | Eligible pairs | Singapore negative | Partner negative | Both negative | Both after every omission |
|---|---:|---:|---:|---:|---:|
| 2019-11 | 23 | 21 | 12 | 11 | 0 |
| 2019-12 | 24 | 23 | 11 | 11 | 1 |
| 2020-01 | 24 | 24 | 24 | 24 | 23 |

For the 23 pairs eligible throughout, joint negative counts were 11, 11 and 23. In 2020-01, each pair shared 16 to 30 days. Partner means ranged from −6.800 to −0.911. At 40 hPa in the same month, all 24 pairs remained jointly negative after omissions. At 45 hPa the 00-only and 12-only comparisons each still had 24 jointly negative pairs. Of 844 paired slots, only 10 partner winds were at exactly the target and 435 had a bracket wider than 5 hPa. The same Singapore launch can occur in multiple pairs.

![Shared negative intervals with Singapore under omissions and partner means at 45 hPa](../files/qbo-matched-neighbours/partners.png)

- In January, the intersection of negative intervals for both members across all 24 pairs was approximately (37.26, 47.66) hPa. Also requiring every omission gives about (38.34, 44.63) hPa. The Bintulu MYM00096441 pair limits the low-pressure edge and the Puerto Princesa RPM00098618 pair the high-pressure edge. The all-pair intersections for both earlier months were empty even without omissions.
- **Omission exception.** Puerto Princesa was the only pair surviving every omission in December and the only pair failing this test in January. In January it matched Singapore on 29 days and 44 launches. Removing days 1 through 5 shifts Puerto Princesa from −0.911 to +0.047, Singapore from −3.945 to −3.540. With linear interpolation in pressure the omitted-window value at Puerto Princesa is +0.049. Relaxing endpoint coverage yields 30 days and 47 launches. The highest omission mean at Puerto Princesa falls to −0.078. Limiting bracket width gives 21 days and 28 launches with maximum +0.336.
- In January, all 13 pairs within 1000 km and all 15 with absolute latitude at most 5 degrees passed the 45 hPa omission check. Requiring interior levels, both clocks or launch differences within 90 minutes separately left all 24 primary pairs negative, with 23 surviving every omission in each case. Limiting bracket width reduced eligibility to 15, all negative and 14 surviving omissions. Under relaxed endpoint requirements all 24 survived omissions.

**Additional test requiring exactly the same dates and times at every station.** Done after observing the pairwise results. Taking all originally eligible stations plus Singapore, the numbers of dates with at least one common nominal time were only 1, 3 and 0 respectively. I therefore selected sites using only eligible launch availability, without wind signs. Adding a site intersects the current time sets. A date counts once. With fewer than 10 common dates no further station can restore eligibility, so that branch may be pruned. I also encoded the two hours separately and enumerated all combinations at the maximum size and one station larger, confirming the maximum and all tied sets. Each set uses its full intersection.

| Month | Maximum partners (plus Singapore) | Tied sets | Every station negative at 45 hPa | Still true after omissions |
|---|---:|---:|---:|---:|
| 2019-11 | 14 | 4 | 0 | 0 |
| 2019-12 | 16 | 14 | 0 | 0 |
| 2020-01 | 13 | 23 | 22 | 9 |

In January, 22 sets had 10 days and 1 had 11. **Tawau MYM00096481 in set 16 is the counterexample.** Its pairwise match gave −1.353 over 27 days and 39 launches. Using only 00 UTC on days 9, 10, 12, 15, 17, 23, 25, 26, 30 and 31 shared by the whole set gives +0.125 at Tawau and −3.915 at Singapore. At Tawau 8 brackets were wider than 5 hPa. Linear pressure interpolation still gives +0.115. Removing just day 31, when only the endpoints were available in this layer, gives −0.013 with log pressure interpolation but leaves just 9 days, below threshold. Intersecting across all stations and all 23 sets before omissions gives about (39.72, 44.74) hPa. Requiring the same stations over all three months with at least 10 common dates in each allows at most 11 partners. Of 6 tied sets, all 6 were negative at every station in January and 4 survived omissions.

**Checks.** A separate program reread 67 archives and used cosine conversion and base-ten logs to check 1824 nonempty means and corresponding window maxima, then the multisite samples. Maximum differences were below $10^{-8}$ m/s. It also performed 26170 checks of pairwise curves at pressure knots, interval endpoints and target levels.

**Attachments and reproduction.** I used Python 3.12.3 and NumPy 2.5.5, plus Pillow and Matplotlib for plotting. The station list's SHA-256 is `d996992a5d84d66fa4b8e9ab92ab6b73d6f9efb413c892ac3776d5fdc08f87c1`. The list and observations may be revised. Compare each station's three-month hash after reproduction. Run the commands below at repository root.

- The program `fetch.py` can retrieve the 67 published station files and the station list. Omit `--download` to check local files only. I retrieved the files in batches from the same directory and tested the helper's manifest only on local files. The program `region.py` produces `sites.csv` and `quality.csv` (including gaps and quality counts). The intermediate directory `local` contains observations and stays local.
- The program `paired_sites.py` produces `matched.csv`, `groups.csv` and `pressure.csv` (pairs, choices and paired intervals). The program `overlap.py` produces `intersection.csv`, `sizes.csv`, `calendars.csv`, `on_calendar.csv` and `calendar_bands.csv` (intersections across pairs, counts by size, common times of tied sets, station means and multisite bands). The field `time_keys` concatenates day and nominal hour into four digits. The program `independent.py` writes `audit.csv` and `cases.csv` (checks and exceptions), and `plot.py` generates `partners.png`. The file `claim.json` only checks the common negative length for opposite zero crossings. All 5 cases passed, detecting 10/10 mutations.
- Optionally `archive_scan.py` writes `screen.csv`. Place the preceding study's three ECMWF archives in `data` under their original names and use ecCodes and its Python interface 2.51.0. This step is separate from the wind comparison.

```sh
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/fetch.py data --download
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/region.py data/igra2-station-list.txt data local results
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/paired_sites.py results local
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/overlap.py local results
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/independent.py data results
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/plot.py results partners.png
python3 tools/hub.py replay qbo-matched-neighbours --strict --auto-mutate
# Optional
python3 problems/qbo-disruptions/files/qbo-matched-neighbours/archive_scan.py data results
```

## Uncertainties

Pairs, tied networks and omissions are highly dependent. Sparse pressure sampling and the choice of shared dates can each affect small signs. Catalogue coordinates only screen stations. Nominally shared hours do not guarantee reaching the target pressure simultaneously. I estimated neither instrument errors nor spatial correlation lengths. Extra decimals on interpolation roots aid reproduction. Results are limited to these months and matching rules and do not establish winds over the whole equatorial belt, physical causes of reversal or temporal ordering.

## Open problems

Would independent high-resolution soundings at Tawau and Puerto Princesa support these near-zero exceptions at intermediate levels? How would the size of the simultaneously observable network vary for windows of the same length starting in other months?
