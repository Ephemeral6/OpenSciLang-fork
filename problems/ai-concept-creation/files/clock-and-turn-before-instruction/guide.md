# Test a claim found in two early research reports

The 7200 one-minute training rows are from [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer) as documented in [collective-answer-loss](../../entries/collective-answer-loss.md). See the [NWS public-domain terms](https://www.weather.gov/disclaimer/). The test inputs are the four `epn-*.csv` tables published with [time-direction-without-labels](../time-direction-without-labels/guide.md). See that record for NCEI source URLs, unlimited reuse metadata, precision, quality mask discrepancy and extraction details. This is an unofficial research use without endorsement. The repository's research material is CC BY 4.0.

Use an isolated copy, Python 3.12 and NumPy. The analysis used NumPy 2.5.5. Read the scripts before use. No participant programs are executed. Their early drafts and the selected passages in Chinese are preserved as evidence. The host saw some versions before return and did not use these readings as feedback. The sender did not provide an area formula, two specific channels or the two phase windows in the assignment. The assignment's room is represented by a placeholder. Participant exploratory filenames in reports are not supplied executables.

~~~text
python -I -B phase.py ../time-direction-without-labels
python -I -B independent.py ../time-direction-without-labels
~~~

Keep previously published results separately. The scripts refuse to replace different results. Each of the four periods contains eight consecutive analysis days starting at 08 UTC on the 20th. The training origin is 16 UTC. A local clock shift of 4 on the second satellite subtracts 4 hours modulo one day. Each pair of windows has the positive window followed by the negative window. In `result.json` the field positive always counts agreement after multiplying by the predicted sign. In the late window this counts negative raw values. The increment test subtracts the mean of adjacent differences before applying the same area calculation. The quadratic test projects out constant, linear and quadratic terms. The three comparisons and the wider evening window are diagnostics. We report every integer shift, no tuning after the scores.

For the prospective comparison use the new public SWPC snapshots, named `primary-late.json` and `secondary-late.json`. Replace RELEASE with the actual ISO UTC creation time of the PR that first published these tests. Wait until the data period has passed. Run both scripts from the same separate working copy, supplying the directory that contains the two new files.

~~~text
python -I -B phase.py future ../snapshots RELEASE
python -I -B independent.py future ../snapshots
~~~

Do not use future observations to choose an offset, extend the deadline, replace missing scores or revise earlier forecasts. Both spacecraft must have complete, unflagged SWPC samples with finite coordinates and absolute magnitudes below 1000 nT for each component. Only GOES-18 supplies the prospective sign. This small new period cannot determine seasonal stability.
