# Outcomes for commitments made before the observations

This is an independent research use of public NOAA/NWS Space Weather Prediction Center (SWPC) [GOES magnetometer data](https://www.spaceweather.gov/products/goes-magnetometer). No operational use or affiliation is intended. See the [public-domain conditions](https://www.weather.gov/disclaimer/). The [primary](https://services.swpc.noaa.gov/json/goes/primary/magnetometers-1-day.json) and [secondary](https://services.swpc.noaa.gov/json/goes/secondary/magnetometers-1-day.json) one-day links change over time. Use the archived snapshots, receipt and hashes here. Research material is CC BY 4.0. Observation times and public release times are UTC.

## Quick recount without executing participant programs

Use clean sibling working copies of three complete earlier attachment folders. Keep their historical outputs. Their names are `lessons-before-forecast`, `first-program-later-questions` and `hidden-error-direction`. Start in a copy of this folder with the same parent. Check source files first. Use Python with assertions enabled. Keep published results separately if testing reproducibility. Place verifies file digests and refuses to overwrite a different file. It never imports the submitted programs. The final source snapshots are placed in both folders that need them.

~~~text
python -I -B place.py all ..
python -I -B recount.py history ../lessons-before-forecast ../first-program-later-questions ../hidden-error-direction ../hidden-error-direction
python -I -B recount.py complete ../lessons-before-forecast ../first-program-later-questions ../hidden-error-direction ../hidden-error-direction
~~~

The final two arguments identify the score-preserving and archive-readout working copies. They may be the same directory. `times.json` gives creation and merge times and head revisions retrieved via GitHub for the three single-commit PRs. The measurement cutoff uses creation, and the recount verifies that even the merge preceded the relevant first target by at least five minutes. The receipt clocks describe host acquisition, not the publication of those forecasts. Use the stated releases to check provenance separately. The recount checks source membership, timing, fixed values against the public packet, absolute errors from rows, mirror decisions, selected summary calculations, paired and balanced randomizations and joint criteria. It does not replace a fresh computation of the raw measures or check every narrative claim.

## Full replay

Use another set of fresh working copies. Inspect all earlier source listings, including participant programs, before running them. File hashes are not a safety boundary. Use the earlier guides to recreate their historical runs and unpack the original measurements in `collective-answer-loss` and `unasked-covariance`. The host used Python 3.12.3, NumPy 2.5.5, one thread each for BLAS, MKL and OpenMP. For the future runs, start here with `python -I -B place.py data ..`. This only adds the acquisition receipt and new source snapshots. Leave the earlier bridge and historical files in place.

From `lessons-before-forecast` run

~~~text
python -I -B score.py U live
python -I -B independent.py U live
python -I -B challenge.py U live
python -I -B claims.py U live
python -I -B alignment.py U live
python -I -B beyond.py U live
python -I -B validate_beyond.py U live
python -I -B before.py U live
python -I -B recipient.py U live
python -I -B rotation.py U live
python -I -B attribution.py U live
~~~

From `first-program-later-questions` run

~~~text
python -I -B splice.py final
python -I -B batch.py U2 4
python -I -B readings.py U2
python -I -B swap.py U2 4
python -I -B ../hidden-error-direction/roll.py U2 4
python -I -B ../hidden-error-direction/recheck.py U2
python -I -B ../hidden-error-direction/post.py U2 4
python -I -B ../hidden-error-direction/remaining.py U2 4
python -I -B ../hidden-error-direction/summary.py U2
~~~

From `hidden-error-direction` run

~~~text
python -I -B recover.py ../lessons-before-forecast ../collective-answer-loss ../first-program-later-questions
python -I -B readout.py store U2
python -I -B readout.py old U2
python -I -B readout.py read U2
python -I -B confirm.py U2
~~~

Run the two recount commands again from this folder. Filenames, panel types, interpretation of method labels and controls follow the three earlier guides. The supplied manifest covers the outputs in addition to the source snapshots. Time measurements in the search files vary across runs. Raw forecast checking and paired score checks are distinct from checking whether the archived constructed arrays meet the constraints. These arrays are numerical counterfactuals. Only the original measured blocks establish what happened in nature. The shorter prospective series is contained in the longer one, with the earlier bridge retained for the designated study as specified. They are not independent time replicates.
