---
statement: With three valid days and two observations per day, arbitrary within-day weights and at most one day deleted, the largest equal-day mean is the average of the two largest daily maxima.
method_name: Maximum mean over two of three days
method_description: Take the larger of each day's two wind components. Subtract the smallest of these three values from their sum and divide by two.
---

# Singapore's 45 hPa mean changes sign with day deletion in 2019-12 and stays negative with half the days retained next month

## Method

The [monthly series study](../entries/qbo-singapore-layer-lead.md) and [day-level study](../entries/qbo-igra-paired-days.md) raised the question of how sensitive the month of the Singapore 45 hPa reversal is to observation selection. The [high-resolution recalculation](../entries/qbo-bufr-thinning.md) found that the negative sign in 2019-11 was unstable and left the next two months open. I tested 2019-12 and 2020-01, separating dates, launch hours and vertical resolution on matched ascents. I had already seen the KIT 1990–2025 monthly table, the 2015/16 and 2019/20 anomalies, earlier IGRA results and individual BUFR profiles for 2019-11. I also considered changes near 40 hPa discussed in [previous work](https://doi.org/10.1029/2021GL093058). I make no causal attribution.

**Criteria set in advance.** I recorded them locally before reading high-resolution winds for the latter two months, without public preregistration. For a month to pass, all the following 45 hPa means must be strictly negative under all three treatments, namely native resolution, thinning to IGRA pressures and IGRA observations. Any nonnegative mean is a counterexample. I retained all eligible observations.

- The 5 initial rules weight valid days equally (equal weights within days), weight individual launches equally, take only 00, take only 12, or equally weight only days with both launches. For the first and last rules also omit every window of 5 consecutive calendar days within the month and recompute on the remaining data. A 30-day month has 57 rules and a 31-day month has 59, counting windows that leave identical samples. These results across rules are highly correlated.
- I also examined 40 hPa, endpoints alone, relaxed coverage, leaving out each launch in turn, the fewest daily means to remove for a sign reversal, arbitrary hour weights with dates fixed and surrounding continuous pressure intervals. After seeing the first two months but before decoding winds for 2020-01, I added the joint test of arbitrary within-day weights and arbitrary day omissions as exploratory work.

**Data and matching.** Accessed on 2026-12-30 (UTC+8). Singapore station 48698 is used. See the [station information](https://www.gruan.org/network/sites/singapore) and preceding record for the distinction between the station name and the release site. I matched ECMWF global upper-air BUFR archived by NOAA NCEI for [2019-11](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz), [2019-12](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/Upperair-BUFR_ECMWF_d201912_c20171005.tar.gz) and [2020-01](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/Upperair-BUFR_ECMWF_d202001_c20171005.tar.gz) to [IGRA version 2](https://doi.org/10.7289/V5X63K0Q) station [SNM00048698](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/SNM00048698-data.txt.zip) using the [2.2 format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt). Following the [NCEI use notes](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ncdc%3AC00975/html) and [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy), I provide programs and derived quantities only. I did not establish a common redistribution licence for raw observations.

- Months and dates use nominal 00 and 12 UTC. Select BUFR edition 3, uncompressed single subsets starting with descriptor 309052, over 300 levels and launch within 3 hours of nominal time. Assign IGRA `RELTIME` to the nearest date, requiring release differences within 300 seconds. Each slot had 1 candidate. All 60, 62 and 62 launches matched, differing by at most 59 seconds. Primary messages use WMO table 18. I used the previous bit-field decoder and cross-checked each level with ecCodes. All IGRA pressure-level sources were `ncdc-gts`.
- Use 20 to 60 hPa in BUFR and 30 to 50 hPa in IGRA, with 100 Pa per 1 hPa. All 2314 IGRA pressure-level records had blank PFLAG, meaning no climatological limits check. Exclude direction or speed codes −9999 and −8888. No −8888 occurred. In both sources exclude missing winds, directions outside 0 to 360 degrees and negative speeds. IGRA and raw wind speed bits use tenths of m/s, divided by 10. For direction from which the wind blows, $\theta$ clockwise from north, take eastward component $u=-s\sin(\theta\pi/180)$, negative for easterlies. Average components at repeated pressures within each profile.
- The main comparison requires valid IGRA winds at 30 and 50 hPa. Native $F$ takes the BUFR value at target pressure. Thinned $T$ first evaluates BUFR at the actual IGRA pressures bracketing the target and interpolates from those pressures. $I$ uses IGRA winds. Use an exact pressure when present, otherwise interpolate linearly in log pressure between the nearest bracketing levels, with at most 1 hPa between levels when evaluating BUFR. No extrapolation. The relaxed sample requires only a matched value or bracket within 30 to 50 hPa. An extreme thinning control uses only the 30 and 50 hPa IGRA winds.

## Evidence

**45 hPa.** Units below are m/s and the order is $F,T,I$. The maxima are taken across all prespecified rules for each treatment. Equal-day weighting first averages the two launches or uses the sole launch available that day. All main $F$ profiles report valid winds at exactly the target. The corresponding counts for $I$ are 0, 4 and 2.

| Month | Launches / days / paired days | Equal days | Paired days | Maximum over rules |
|---|---|---|---|---|
| 2019-11 | 46 / 30 / 16 | −0.981, −0.786, −0.777 | +0.605, +0.631, +0.604 | +1.826, +1.858, +1.815 |
| 2019-12 | 48 / 29 / 19 | −1.161, −1.078, −1.060 | −0.965, −0.951, −0.941 | +0.593, +0.455, +0.468 |
| 2020-01 | 50 / 30 / 20 | −4.505, −4.356, −4.316 | −4.969, −4.791, −4.761 | −3.808, −3.672, −3.636 |

- Days 14 and 15 in 2019-12 and day 27 in 2020-01 lacked eligible launches. All 5 basic rules in December gave negative means, but 8/59 results were nonnegative in each treatment. Taking paired days and dropping days 24 through 28 leaves 14 days. All three means turn positive. All 177 results in January were negative. Relaxing coverage gives 49 and 51 launches in these two months, with maxima over rules and treatments of +0.319 and −3.631 respectively. Leaving out any one launch and reweighting the days does not change the negative sign in any of the three main monthly samples.
- Changing only hour weights while weighting every available day equally, November $F$ reaches at most −0.063, while $T,I$ can reach +0.169 and +0.178. Taking only paired days also changes the dates, allowing $F$ to turn positive. The December upper ends are +0.557, +0.514 and +0.541. Under equal weights within days, December requires at least 4 arbitrary daily means removed for a positive sign. Confining omissions to one calendar block requires at least 5, 4 and 4 valid days removed respectively.
- At 40 hPa the equal-day $F$ means were +3.278, +1.144 and −6.815. Taking only 12 UTC in December gives −0.331. Estimating 45 hPa solely from 30 and 50 hPa gives equal-day means +3.514, +4.622 and +2.486, reversing even January's sign. In January's main sample $F$ and $T$ had opposite signs on 2 launches, as did $T$ and $I$ on 2 launches. The latter were day 11 at 12 and day 12 at 00 UTC, both near zero.

![Common negative-wind intervals across treatments and calendar rules, and worst-case monthly means](../files/qbo-sampling-envelope/limits.png)

**Common negative intervals.** Hold the same ascents fixed over 30 to 50 hPa and require $F$ to be evaluable without extrapolation at the stated resolution throughout. Only November day 12 at 00 UTC is additionally excluded because valid winds extend only to 49.4 hPa. The monthly samples contain 45, 48 and 50 ascents. Between consecutive knots in the union of actual pressure levels each monthly curve is affine in log pressure. Solve the strict negative inequalities simultaneously on each segment and merge adjoining parts. Even when different curves are nonnegative at opposite ends, an interior shared negative interval is detected. The following endpoints are rounded in hPa and exclude the actual zero crossings.

| Month | Equal days only | Basic 5 rules | Including all consecutive 5-day omissions |
|---|---|---|---|
| 2019-11 | (43.15, 46.96) | Empty | Empty |
| 2019-12 | (40.75, 45.96) | (41.08, 45.11) | (42.19, 44.43) |
| 2020-01 | (36.66, 48.04) | (37.27, 47.91) | (37.65, 47.51) |

The low-pressure edge in the final column for December is set by equal-day $I$ removing the window starting on day 21 and the high-pressure edge by paired-day $F$ removing the window starting on day 24. Both January edges are set by paired-day $F$, omitting windows starting on days 22 and 21 respectively.

**Exploratory joint upper bound.** Fix a data treatment. Give the available winds within each day arbitrary nonnegative weights summing to one, then remove at most $k$ of the $D$ valid days. Retained days still have equal weights. Sort the daily maxima as $b_1,\ldots,b_D$ in increasing order. The largest attainable monthly mean is

$$U_k=\frac{1}{D-k}\sum_{j=k+1}^D b_j.$$

A within-day convex combination cannot exceed the daily maximum. Retaining the largest $D-k$ values achieves equality, and fewer deletions cannot exceed this mean. Compute upper ends separately and maximize across treatments, without switching treatments between days. In January at 45 hPa, the upper ends for $k=0,5,15$ were −3.427, −2.266 and −0.222 m/s. The last is attained by $I$, with $F,T$ bounded by −0.312 and −0.244. For $k=5$, the common negative interval containing 45 hPa is about (38.22, 46.51) hPa. On each segment in log pressure, $U_k$ is the maximum of finitely many affine functions, hence convex. Starting at 45, move outwards to the first nonnegative endpoint on each side and use bisection to find the roots. This locates only the component containing the target.

**Additional reports and controls.** On first reading January, a template assertion from the preceding work failed. I consulted the [ECMWF templates](https://confluence.ecmwf.int/spaces/ECC/pages/51730876/BUFR%2Btemplates), [archive description](https://cpaess.ucar.edu/sites/default/files/2023-08/Ingleby-Bruce.pdf#page=21) and ecCodes [sequence](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/31/sequence.def) and [element tables](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/27/element.table), adding 309050, 309051 and 309057. Some messages inserted another 57 bits after 301128. I corrected the offsets and reread all three archives. Of 255486 messages, 254751 had comparable numeric station labels. All agreed with the payload identifiers. Both tests of membership at this station agreed for every message.

- Starting at 12 UTC on January day 10, the station had 86 additional reports of type 309050. Of these, 43 shared the same release second as the main series, with two fewer wind levels each. The multisets of time displacement, pressure, wind direction and speed agreed for all 22752 valid winds between 20 and 60 hPa. These were counted once. The other 43 reports at 06 or 18 UTC had no levels in this range.
- November day 1 at 12 and day 19 at 12, and January day 16 at 12 UTC had reversals of elapsed time. None entered the main sample. November day 19 at 12 UTC entered the relaxed sample, retaining the timing caveat in the earlier work.
- I independently recomputed using cosine conversion, base-ten logs, direct grouping and intersections of each curve's negative intervals. The two analyses share decoded inputs. The 882 components and 2100 rule means differed by less than $10^{-8}$ m/s and boundary errors for 9 interval sets were below $10^{-8}$ hPa. The 288 November components comparable with the earlier study also matched within this tolerance. For arbitrary day removal and hour weighting I also exhaustively checked 18 small cases and verified signs on each side of roots.

**Attachments and reproduction.** Download the four files above to `data` with their original names. The programs import the checked `stations.py`, `compare.py` and `verify.py` from the sibling [preceding record's directory](../files/qbo-bufr-thinning/verify.py). Python 3.12.3, NumPy 2.5.5 and ecCodes and its Python interface 2.51.0 were used, plus Pillow and Matplotlib for plotting. Run from repository root. Intermediates in `local` contain observations and are omitted from the record.

- The program `series.py` checks SHA-256 of each archive and corresponding IGRA month and matches launches. The program `sampling.py` writes `inputs.csv`, `flights.csv`, `pilots.csv` (sources, quality and overlap), `point.csv`, `rules.csv`, `summary.csv` (profiles and rule results), `trim.csv` and `selectors.csv` (minimum deletions and selector witnesses). Deletions are searched through half of the days. Blanks mean no reversal within that range.
- The program `bands.py` produces `bands.csv` and `envelopes.csv` (continuous intervals and knot extrema). The program `extreme.py` writes `adversarial.csv`, `worst_knots.csv` and `worst45.csv` (joint upper ends, pressure checks and target component). The program `audit.py` generates `audit.csv`, and `plot.py` generates `limits.png`. The file `claim.json` tests only the three-day sorting identity. All 5 cases passed, detecting 7/7 mutations.

```sh
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/series.py data local
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/sampling.py local results
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/bands.py local results
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/extreme.py local results
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/audit.py local results
python3 problems/qbo-disruptions/files/qbo-sampling-envelope/plot.py results limits.png
python3 tools/hub.py replay qbo-sampling-envelope --strict --auto-mutate
```

## Uncertainties

Sign stability concerns only these observed days and hours under the specified interpolation rules. Missing launches were not imputed. Instrument error, pressure quantization and intraseasonal dependence were not modelled. Continuous intervals describe interpolated curves. Decimal endpoints do not indicate actual vertical resolution. Both archives record the same ascents. Three selected months at one station cannot establish equatorial means, dynamical mechanisms, general ordering or forecast skill.

## Open problems

Do neighbouring stations exhibit similar common negative intervals on the same observation dates? If hour weights cannot adapt to the day's wind, how small must the retained fraction of days become for reversal to be possible?
