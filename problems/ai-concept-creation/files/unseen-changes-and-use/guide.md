# Three opportunities to notice changes that an earlier test might miss

## Inputs and order

Use fresh copies. Keep the current directory next to the earlier attachment directories in `parents.json`, or pass their common parent as the argument to `recover.py`. The archived data and assignment records are the ones in [teaching-across-unseen-questions](../teaching-across-unseen-questions/guide.md). That directory credits the [UCI Airfoil Self-Noise source](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). `prepare.py` reconstructs grouped, filtered, rescaled and anonymized curves from the original. The other inputs are from [curvature-without-response](../curvature-without-response/guide.md) and [five-new-directions](../five-new-directions/guide.md).

Inspect all scripts, `programs.txt` in the teaching study and `snapshots.txt` here before executing anything. The observations and reports are research material. Hash checks do not isolate participant code. I used Python 3.12.3 and NumPy 2.5.5 with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1. Keep published results separately. Many programs refuse to overwrite different bytes. To rerun the final scoring without doing every numerical derivative again, keep all the published probe files. The later programs use those stored directions. The initial probes were located before any A or B outcome scoring.

~~~text
python -B recover.py ..
python -B prepare.py
python -B assemble.py
python -B unpack.py
python -B unseen.py controls
python -B unseen.py students
python -B verify_unseen.py
python -B separate.py
python -B restore_visits.py
python -B sampling.py test
python -B sampling.py track
python -B sampling.py outcomes
python -B before_submission.py rounds
python -B audit_L32.py
python -B later.py external panels L21 L31 L32 L33 L34 L35 L36 L41 L42 L43 L44 L45 L46
python -B evaluate_B.py score panels/B.csv
python -B scope.py
~~~

To repeat the finite-difference search itself, start without the twelve `probe-L3*.json` and `probe-L4*.json` results. After `unpack.py` and before `audit_L32.py` run the two commands below. Each takes up to four workers. The full B table in this replay also contains responses. Only its first four columns are used to define probe queries.

~~~text
python -I -B wave_scan.py 3 3
python -I -B wave_scan.py 4 3
~~~

## Interpretation

* The first six old measurements are fixed for every row in `matched.csv`, up to the recorded tolerance, within one author, site, old-answer version and row index. Sources switch only the projection outside the four-dimensional span. The original forecasts can differ on old questions. Constructed counterfactuals are neither measured levels nor fresh submissions. `separate.py` is a descriptive follow-up using 272 pairs per question, with the same 1e−8 threshold for a standardized answer difference. It verifies the row losses against the stored aggregates.
* The two directional scans in `probe.py` exchange older and newer versions. Positive results require both the leading-direction perturbations and projection removal and reversal. A thresholded derivative rank is not an exact count of changes accessible at all magnitudes. `audit_L32.py` supplies an additional source-based check on seven independent level contrasts. `scope.py` is a later analysis prompted by the B result of L41. `later-L21.json` concerns the previously selected motivating case. `later.json` concerns the older tangent continuation forecasts. The files have different endpoints.
* `visits.json` includes absent and returned statuses, repeated hashes and actual times. `restore_visits.py` reconstitutes only observed, reviewed candidate bytes. `sampling.py` evaluates those and the official programs. The recorded times are host timestamps. Sampling was limited to a single named artifact, excluding unsubmitted internal reasoning and all other exploratory scripts. `before_submission.py rounds` concerns the separately selected L24. It is not part of the subsequent twelve.
* The experimental plans and thresholds for sampling and the two tangent continuations are in the curvature record. The numerical detector plan and L21 probe are in the five-direction record. Its manifest covers the original L21 delivery. This replay uses the full review list from the 30-session account. Code and measurements for the relevant versions are identical. Tables of real errors are averages over measured curves. Signed and zeroed training directions, synthetic probes and their number are not additional independent subjects.
