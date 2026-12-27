---
statement: With KIT v30 Singapore monthly winds, a score T including the three-month trend strictly above 73/30 m/s triggers in 2015-12, 2019-12 and 2021-01. The score in 2002-07 equals the cutoff and does not trigger.
method_name: A one-step test extrapolating the middle-level wind from the three-month change
method_description: Compare the weaker flank wind minus the middle-level wind extrapolated from its three-month trend with a given cutoff.
---

# In Singapore the 45 hPa wind reversed in 2019-11, two months before the 40 hPa wind

## Method

Looking only at 40 hPa, the 2019-12 profile did indicate a reversal the following month. At the same station the 45 hPa monthly mean had already turned easterly in 2019-11. A one-month lead therefore depends on which level defines the target.

I studied the first three questions in `qbo-disruptions`. I already knew of the 2015/16 and 2019/20 quasi-biennial oscillation (QBO) disruptions and reports of slowing in 2010/11. The area averages and altitudes in [Kang et al. (2020)](https://acp.copernicus.org/articles/20/6541/2020/) and [Kang and Chun (2021)](https://acp.copernicus.org/articles/21/9839/2021/) differ from fixed pressure levels at one station. Here a reversal means a change of sign in the station's monthly mean zonal wind. I recorded windows, filters, lead, comparisons and decision criteria locally before computing study-period results. There was no public preregistration.

**Data.** I used Kerzenmacher and Braesicke's [KIT v30 archive](https://zenodo.org/records/22238623) and [KIT station documentation](https://www.atmohub.kit.edu/english/807.php). The main period covers 432 months from 1990-01 through 2025-12 at Singapore Changi, station 48698. I used 50, 40 and 30 hPa from `qbo.dat`, added 45 and 35 hPa from `singapore.dat` and checked common levels. Divide text values by 10 for m/s. Positive indicates eastward flow (westerly), negative westward flow (easterly). Empty or missing values break runs. In the main table, N of 0 means interpolation or extrapolation, and 1 through 9 indicates fewer than 10 daily values. I excluded flagged observations. All seven main levels were unflagged and complete for this period. The finer table has no per-value N field.

**Retrospective detection.** Let $u_p$ denote wind at pressure $p$ and $J=\min(u_{50},-u_{40},u_{30})$. Compare $J>0$, $J>2$ m/s and $J>0$ for at least two consecutive months. Consecutive detections form one episode. The reference windows are 2015-12 through 2016-05 and 2019-12 through 2020-05. Any overlap counts as detection. Other episodes are listed separately. I also checked which inner levels were easterly with both flanks westerly.

**One-month lead test.** The target in each window is the first month with a strictly positive to strictly negative transition at 40 hPa. Only the immediately preceding month is a correct alert. Earlier and later alerts count as errors. I included every month with $u_{40,t}>0$ and data for the three current levels, the start of the three-month change $u_{40,t-3}$ and the next 40 hPa value. The next value is used only to evaluate the outcome. Baseline $B$ measures how far the middle wind falls below the weaker flank. $T$ extrapolates the middle wind alone by one month at its mean rate of change over three months.

$$
B_t=\min(u_{50,t},u_{30,t})-u_{40,t},\qquad
T_t=B_t+(u_{40,t-3}-u_{40,t})/3.
$$

Consecutive westerly months at 40 hPa form a spell. I separated the two spells containing correct alert months. Any alert in another spell counts as a false-alert spell. I tested strict exceedance of 0, then strict exceedance of each score's maximum through 2015-10. I also calculated the fewest false alerts achievable with one high-score threshold catching both events, counting ties with the weaker event as alerts. I would favor the trend only if, at two hits, it reduced false spells without increasing false months and lost no hits at the zero cutoff.

## Evidence

### An additional pressure level changes the onset month

The table lists **all** months with positive winds at 50 and 30 hPa and a negative wind at one or more inner levels, in m/s. The last column tests only for an easterly at 40 hPa between two westerlies.

|Month|50|45|40|35|30|J|
|---|---:|---:|---:|---:|---:|---:|
|2016-01|5.1|−0.6|−1.7|3.1|10.0|1.7|
|2016-02|4.8|−1.3|−6.6|1.6|9.5|4.8|
|2016-03|5.7|−1.0|−15.5|−9.9|2.1|2.1|
|2019-11|2.8|−0.4|3.4|7.2|7.3|−3.4|
|2019-12|4.5|−1.2|0.5|6.2|4.8|−0.5|
|2020-01|2.2|−4.6|−6.3|2.3|3.7|2.2|

![Five wind levels in two Singapore winters. Outlines show inner easterlies flanked by westerlies.](../files/qbo-singapore-layer-lead/winds.png)

- $J>0$ detected 2016-01 through 2016-03 and 2020-01. $J>2$ m/s detected 2016-02 through 2016-03 and 2020-01. Both hit 2/2 windows, missed 0/2 and produced no other episodes. Requiring two consecutive months hit only 1/2, missing 2020.
- Using 45 hPa, both episodes last three months and the second starts in 2019-11. The lower easterlies of −0.4 and −1.2 m/s were weak. Requiring all three magnitudes strictly above 2 m/s with 45 hPa as the center leaves only 2020-01. Only 2016-03 had simultaneous easterlies at 35, 40 and 45 hPa with positive flanks. The sampled levels cannot establish the exact layer thickness.

### Adding the trend did not reduce false alerts

There were 17 westerly spells and 233 eligible months. The correct alert months were 2015-12 and 2019-12. Their $B$ scores were 2.2 and 4.0 m/s and their $T$ scores were $184/30$ and $193/30$ m/s. The frozen cutoffs used maxima over the first 166 eligible months, leaving 67 for evaluation. In every row below both methods hit 2/2 and missed 0/2. Each error column gives false months and false non-target spells, with their respective denominators.

|Rule|B false months, spells|T false months, spells|
|---|---:|---:|
|Strictly above 0|10/231, 5/15|17/231, 9/15|
|Strictly above frozen cutoff, from 2015-11|0/65, 0/4|1/65, 1/4|
|Hold out each spell, strictly above maximum of other non-target spells|1/231, 1/15|1/231, 1/15|
|Retrospective highest inclusive cutoff catching both|0/231, 0/15|0/231, 0/15|

The frozen cutoff for $B$ was 1.1 m/s from 1997-07. For $T$ it was $73/30$ m/s from 2002-07. The sole false alert under the latter cutoff was 2021-01. The middle wind had fallen from 12.8 to 4.7 m/s over three months, with flanks at 5.3 and 7.2 m/s. Thus $B=0.6$ and $T=3.3$ m/s. The following month the middle wind rebounded to 7.3 m/s.

I summed squared differences in circular calendar month, 40 hPa wind and the flank contrast $u_{30}-u_{50}$, scaled by 2 months, 5 m/s and 10 m/s respectively. From each non-target spell I took the closest month, breaking ties by earliest date. The closest control for both targets was 2021-01, showing that rapid deceleration can be followed by recovery. Even the best retrospective cutoff for the core alone, $-u_{40,t}$, catching both produced 15/231 false months and 7/15 false spells. Adding the same trend term still gave 8/231 months and 6/15 spells.

**Stress tests.** The spell holdouts flagged 1997-07 and 2021-01 falsely, respectively. With the training maximum over other non-target spells as the cutoff, one false spell follows mechanically when the unique maximum is held out. I additionally defined a full cycle from one westerly onset to the month before the next, holding out each of 16 complete cycles and excluding training input and outcome windows overlapping the test cycle. Both rules hit 2/2 with 1/220 false months and 1/14 false non-target cycles. Moving the frozen-cutoff test to a two-month lead gave 0/2 hits for both, with 2/65 and 3/65 false months respectively. These two checks were exploratory.

I also tested transfer to 1953-01 through 1989-12. Station numbers in the text correspond in turn to Canton Island 91700, Gan 43599, Singapore Paya Lebar 48694 and Changi 48698. Requiring no station change from $t-3$ through $t+1$, neither frozen cutoff triggered in 99 eligible unflagged months or in 240 months including flagged values. At 40 hPa, 185 months carry flag 0 in this earlier period, limiting comparability of the coverage.

### Reproduction

The [fixed archive](https://zenodo.org/records/22238623) specifies CC0 1.0, while the NetCDF file specifies CC BY 4.0. I credit the authors and version and supply derived tables. Obtain the originals from the archive. Place `qbo.dat`, `singapore.dat` and `radiosonde_tropical_eastward_wind_195301-202608.nc` together. I ran Python 3.12.3 in the attachment directory. The main script needs only the standard library. The separate check used h5py 3.14.0 and NumPy 1.26.4. Plotting used Matplotlib 3.7.5. Here `data` is the input directory and `out` a new output directory.

```sh
python qbo.py data --out out
python verify_nc.py data/radiosonde_tropical_eastward_wind_195301-202608.nc out
python figure.py out/months.csv new-winds.png
```

- `qbo.py` generates monthly winds and scores in `months.csv`, episodes by level in `levels.csv`, false alerts by rule in `scores.csv`, spell and cycle results in `folds.csv` and `cycles.csv`, all matched controls in `controls.csv` and earlier months in `earlier.csv`. Suffixes `_10` and `_30` mean divide by 10 and 30 respectively for m/s. `figure.py` renders `winds.png`.
- `verify_nc.py` independently reads the NetCDF file and recomputes months and scores. Of 2,160 five-level monthly values, one differed. For 2010-04 at 30 hPa, `qbo.dat` gave −27.1 and the finer table and NetCDF gave −27.2 m/s. The middle wind was negative that month, with no effect on candidates or alerts. NetCDF `u_qc` is 0 throughout the study period, labeled interpolated in its metadata. It cannot be interpreted as the main table's N. The three files share observations.
- `claim.json` checks the $T$ trigger, including equality at 2002-07 and the 2021-01 false alert. `python tools/hub.py replay qbo-singapore-layer-lead --strict --auto-mutate` passed 10 cases and detected 9 mutations. This covers only the supplied arithmetic.

## Uncertainties

Both disruption years were known in this retrospective test. The cutoffs use earlier data, but I did not verify real-time vintages, publication dates or data latency. Spell and cycle holdouts also use future reference periods. Zero false alerts cannot be extrapolated to general forecast skill. The sign of −0.4 m/s particularly warrants checking individual soundings. I did not decompose waves, compute a momentum budget or assess the entire equatorial belt. Timing at one station cannot identify the driver.

## Open problems

Reconstruct 45 and 40 hPa monthly means separately from individual soundings, comparing the two launch times and nearby stations. Does the weak 2019-11 easterly survive changes in sampling and vertical interpolation?
