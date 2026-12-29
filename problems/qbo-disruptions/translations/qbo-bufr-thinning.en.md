---
statement: For a monthly wind estimate weighting valid days equally, the change from removing single-time days equals their fraction of days times the difference between the two day-type means.
method_name: Computing the selection shift from day-type counts
method_description: Divide the number of single-time days by the total, then multiply by the paired-day mean minus the single-time-day mean.
---

# Day selection reverses Singapore’s 2019-11 mean wind at 45 hPa and vertical thinning can do so under relaxed coverage

## Method

The [monthly table study](../entries/qbo-singapore-layer-lead.md) read −0.4 m/s at 45 hPa for Singapore in 2019-11. The [day-level study](../entries/qbo-igra-paired-days.md) found that requiring both times on the same day could turn a negative IGRA estimate positive. Yet no primary sounding had a valid reported wind exactly at 45 hPa. Does this selection effect persist in high-resolution messages from the same launches?

I had seen the KIT monthly series for 1990–2025, the 2015/16 and 2019/20 anomalies and the previous interpolated values for individual soundings. I inspected message headers, station codes and array lengths in the first 64 MiB of each of two NOAA streams, then recorded selection and criteria locally before reading high-resolution Singapore wind values. No public preregistration. I study only observational sensitivity in 2019-11. If thinning reverses the strict matched monthly sign for a fixed day selection or if the high-resolution and thinned estimates do not both change sign with day selection, I would not primarily attribute the main sign change to day selection. I also examine 40 hPa, consecutive-day deletion and relaxed coverage. Significance-based selection, time segmentation and dropping the largest discrepancy are post hoc.

**Data and station.**

- [NOAA NCEI raw upper-air data](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive), specifically the [2019-11 global BUFR archive](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz) collected by the European Centre for Medium-Range Weather Forecasts. The [older documentation](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/doc/Upperair-BUFR_ECMWF_doc_c20171005.txt) lists coverage only through 2017. I read the later monthly file linked above. The preliminary inspection of the [NWSTG archive for that month](https://www.ncei.noaa.gov/data/nws-global-upper-air-bufr/archive/Upperair-BUFR_d201911_c20191211.tar.gz) showed repeated transmissions near its start. I did not pool it with the first stream.
- Durre et al. (2016), [IGRA Version 2](https://doi.org/10.7289/V5X63K0Q), [SNM00048698 period-of-record file](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/SNM00048698-data.txt.zip), 2019-11 under the [v2.2 format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt). Sources accessed 2026-12-30 (UTC+8). Cited under [NCEI use information](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ncdc%3AC00975/html) and [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy). A common redistribution license for the raw observations was unconfirmed. Only programs and derived statistics are included.
- I refer to Singapore station 48698. The [GRUAN station page](https://www.gruan.org/network/sites/singapore) gives observatory coordinates. Its [site notes](https://www.gruan.org/data/site-diary/sites/overview?cHash=13ac00aaadaf9d9c3230ba90a1bbf667&tx_gruanjournal_site%5Baction%5D=show&tx_gruanjournal_site%5Bcontroller%5D=Site&tx_gruanjournal_site%5Bsite%5D=16&tx_gruanjournal_site%5Btemp%5D=Site+list) report use of the Changi Airport identifier for radiosondes. The first coordinates in BUFR are 1.34041°N, 103.88795°E, with final catalogue coordinates 1.37°N, 103.98°E. The earlier use of Changi followed the station name and does not establish launch at the airport.

**Matching.** The monthly package contains 120 files and 78970 messages. Select high-resolution, uncompressed, single-subset Edition 3 BUFR messages with first descriptor 309052. Use block and station numbers in the first two data fields and cross-check the additional section. Match the observation-section launch date and time down to seconds (time significance code 18) to the nearest nominal 00 or 12 UTC within 3 hours. Interpret IGRA `RELTIME` on the date closest to the nominal time. Require release times within 5 minutes, assigning month and day by nominal slot. Each slot has exactly 1 candidate. No tie breaking is needed. There are 60 matches with differences of 0 to 57 seconds and IGRA pressure source `ncdc-gts` throughout. The streams report the same launches.

- Using [ecCodes WMO Table 18 sequences](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/sequence.def) and [elements](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/element.table), read winds only from the first repeated sequence 303054. Keep trailing 303051 shear entries separate from wind arrays. Require over 300 levels per message. Counts range from 1623 to 4254. All 31498 valid winds between 20 and 60 hPa have position displacements. Level significance markers serve as a check and are not wind quality grades.
- Use IGRA pressure levels between 30 and 50 hPa in Pa, with 100 Pa per 1 hPa. All 711 levels have blank PFLAG, indicating no climatological limit check. Remove direction or speed codes −9999 and −8888. This leaves 551 valid winds. No −8888 occurred. Exclude missing values, directions outside 0 through 360 degrees and negative speed in both streams. Divide IGRA speed by 10. Decoded BUFR is already in m/s.
- For direction $\theta$ clockwise from north indicating where wind comes from, first compute the eastward component $u=-s\sin(\theta\pi/180)$. Positive is westerly and negative easterly. Average components at a repeated pressure within a sounding. The primary sample requires IGRA winds at both 30 and 50 hPa and BUFR coverage of the target and necessary brackets. Use an exact pressure first, otherwise interpolate $u$ linearly in log pressure on the closest valid bracketing levels. The maximum BUFR bracket width for this step is 1 hPa. No extrapolation.

**Per-sounding decomposition.** Let $F$ be the native-resolution BUFR target, $T$ the value after keeping only BUFR winds at the IGRA interpolation endpoints and interpolating again, and $I$ the estimate from IGRA itself. Using the nearest bracket means that thinning to all valid IGRA pressures and then interpolating gives the same $T$ in this main sample. Hence

$$
I-F=(T-F)+(I-T).
$$

The first term changes only the pressures used. The second retains product differences, including selection among repeated pressures, processing and encoding. Within a fixed sample, weight times equally within days, then valid days equally. For $n$ days with both times averaging $a$ and $m$ days with one time averaging $b$, the paired-day mean minus the original mean equals $m(a-b)/(n+m)$. This holds separately for the three estimates.

## Evidence

**The main reversal persists at native resolution.** All 46 soundings in the previous main comparison have valid winds directly at 45 hPa in BUFR, with a single reading in 30 soundings and two in 16. None had an IGRA wind exactly there. Table entries are eastward components in m/s. The first row weights days equally and the second weights launches equally.

| 45 hPa selection | Days | Launches | $F$ | $T$ | $I$ | $T-F$ | $I-T$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| All days | 30 | 46 | −0.981 | −0.786 | −0.777 | +0.194 | +0.009 |
| All launches | 30 | 46 | −0.429 | −0.294 | −0.297 | +0.135 | −0.003 |
| 00 only | 26 | 26 | −0.368 | −0.424 | −0.427 | −0.057 | −0.002 |
| 12 only | 20 | 20 | −0.509 | −0.123 | −0.128 | +0.386 | −0.005 |
| Both times | 16 | 32 | +0.605 | +0.631 | +0.604 | +0.025 | −0.027 |
| Single time | 14 | 14 | −2.794 | −2.406 | −2.355 | +0.388 | +0.051 |

Requiring paired days changes $F,T,I$ by +1.586, +1.417 and +1.381 respectively. All three go from negative to positive. The pressure selection effect with all days equally weighted is +0.194, far smaller than day selection. It drops to +0.025 on paired days, so thinning differences also depend on the sample.

![Four monthly selections at 45 hPa over Singapore and changes from thinning all 46 soundings](../files/qbo-bufr-thinning/sampling.png)

**Single-sounding discrepancies behind the monthly mean.** Averaging absolute values within days and then across days gives 0.962 for $|T-F|$, 0.100 for $|I-T|$ and 0.987 for $|I-F|$. The absolute differences do not form an additive decomposition. Thinning increased 27 estimates and reduced 19, changing 6 signs. Signs of 5 daily means also changed. $I$ and $T$ agree in sign on all 46 soundings.

- On 2019-11-02 at 00 UTC, $F,T,I$ are +6.799, −0.313 and −0.246. Between 30 and 50 hPa BUFR has 201 distinct valid pressures while IGRA has only the two endpoints. The thinning difference is −7.112, the largest absolute change of the month. 2019-11-10 at 12 UTC shows the opposite direction at +4.847.
- Alternatively select BUFR pressures flagged as [standard, maximum wind or significant wind levels](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/codetables/8042.table), still averaging all valid components at each selected pressure. Of the 46 soundings, 39 have exactly the same pressure set as valid IGRA winds. The 45 hPa interpolation differs visibly only on day 2 at 00 and day 3 at 12. Selecting these pressures gives a monthly mean of −0.510. Dropping day 2 at 00 gives −0.802, against −0.803 for thinning to IGRA levels and −1.249 at native resolution. I could not identify at what stage intermediate levels on day 2 were lost to IGRA.
- Interpolating only the 30 and 50 hPa IGRA winds to 45 hPa gives +3.514. This extreme thinning can reverse the monthly sign even with dates unchanged. Actual IGRA usually retains intermediate levels.

**A counterexample with relaxed coverage.** Remove the endpoint requirement, retaining direct or bracketed 45 hPa winds within 30 to 50 hPa with paired BUFR data. This recovers three launches on day 10 at 00, day 19 at 12 and day 22 at 12. Across all 49 launches with equal day weights $F,T,I$ are −1.111, −1.023 and −1.003. On only the 19 paired days they are **−0.197, +0.015 and +0.015**. With these days fixed, pressure thinning can flip the near-zero sign.

On day 19 at 12 the same pressure includes observations far apart in time. The 3 valid 45 hPa winds occur 4122, 5090 and 5092 seconds after launch. Splitting at 4574 seconds, the median time at the minimum pressure with valid wind, gives −1.760 early and −2.686 late. Retaining through the corresponding median time in each sounding gives $F,T,I$ of −0.181, +0.037 and +0.015 for the 19 paired days. The sign difference persists. This truncation leaves the 46 main comparisons unchanged. It is a time filter without assigning a physical state to each late point.

**Other checks.**

- Linear pressure interpolation gives −0.981, −0.770 and −0.761 for $F,T,I$ over all primary days. Using the first or last valid value in message order at repeated pressure gives primary all-day $F$ of −0.971 or −0.991 respectively, both positive on paired days. Changing the maximum BUFR bracket width to 0.3 or 2 hPa leaves the main comparison unchanged. Across 26 deletions of 5 consecutive calendar days, all-day $F$ ranges from −2.550 to +0.061 and is positive only when deleting days 21 through 25.
- At 40 hPa the same 46 soundings yield all-day $F,T,I$ of +3.278, +2.788 and +2.752. Thinning changes the mean by −0.490, opposite to 45 hPa. Restricting to the 16 paired days gives +5.081, +4.641 and +4.594.
- Among 551 valid IGRA wind levels on 60 soundings, 550 have a valid BUFR wind at exactly the same pressure. The exception is 50 hPa on day 12 at 00, outside that sounding's immediate brackets for 45 and 40 hPa. The 550 common pressures have a mean absolute component difference of 0.166. Controls use easterly and westerly winds, missing values, prohibited extrapolation, a straight line in log pressure and an interior trough.
- I also wrote a fixed-width reader. Expanding 309052 under Table 18 gives 322 leading bits followed by a 16-bit main repeat count and 168 bits per level. I checked elapsed time, significance, pressure, non-coordinate geopotential height, direction, speed and missing values on all 179146 levels against ecCodes. All pass within `1e-7` in each field's own units. Recomputing with cosine and base-ten logarithms gives maximum absolute difference below `5e-11` across all three wind estimates in the 92 matched level comparisons against the main output.

**Reproduction.** Download the ECMWF monthly file and the IGRA station archive above, retaining original filenames. Run in the [attachment directory](../files/qbo-bufr-thinning/stations.py). The original monthly file is about 1.53 GB. Code checks SHA-256 of the full monthly file and SHA-256 of IGRA records for 2019-11. I used Python 3.12.3, NumPy 1.26.4, ecCodes and its Python interface 2.51.0, plus Pillow and Matplotlib fonts for plotting.

- `stations.py` reads and matches. `compare.py` writes `metadata.csv` (launches, offsets, repeated levels and flags), `profiles.csv` (individual components and pressures), `daily.csv` (daily values), `matched.csv` and `coverage.csv` (matching and coverage choices), and `delete.csv` (deletions). IGRA individual estimates and availability match the [previous table](../files/qbo-igra-paired-days/november.csv) at its displayed precision.
- `verify.py` writes `bits.csv` (field and numerical checks), `same_pressure.csv` (same-pressure differences), `phases.csv` and `phase_means.csv` (time segments and means). `marked.py` writes `flags.csv` and `flag_summary.csv` (flag-based selection). `plot.py` generates `sampling.png`. `claim.json` checks only the selection identity, with rounded day-type means in the example.

```sh
python -B compare.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip ../qbo-igra-paired-days out
python -B verify.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip out
python -B marked.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip out
python -B plot.py out sampling.png
```

## Uncertainties

Native resolution refers only to levels preserved in the messages. BUFR pressure is quantized to 0.1 hPa and winds and pressure may undergo instrumental and message processing. Thinning cannot establish which stream is closer to the true atmosphere or recover missing winds. Marked levels can depend on the wind profile itself. The relaxed positive sign is near zero and particularly sensitive to encoding. Both decoding approaches share the archive and format definitions. I did not analyze waves, momentum balance, global representativeness or forecast skill.

## Open problems

Can the intermediate wind level discrepancy on 2019-11-02 at 00 UTC be traced to the original alphanumeric reports or archive integration? Would the negative sign at 45 hPa persist under changes in both day and level selection when the same pairing method is applied in 2019-12 and 2020-01?
