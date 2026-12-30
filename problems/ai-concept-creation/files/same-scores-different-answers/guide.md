# Finding a second value with the same score

The original data are [NOAA/NWS SWPC GOES magnetometer observations](https://www.spaceweather.gov/products/goes-magnetometer). See [NWS terms](https://www.weather.gov/disclaimer/). The preceding record questions-and-real-future-blocks supplies the historical and future join information and relates each section to the other authors' analysis. The data panels used here are derived measurements and numerical interventions. No new physical paths were observed. Programs and related study materials are under CC BY 4.0.

## Origin of the inputs

The earlier study measured six second-wave quantities on two historical and subsequently observed periods of twelve clips each. The clips are paired with second-version rolling point predictions made from the prefix ending six minutes before the target. For each quantity, the first six D2 clips form the first panel, and the next six form the second. U2 supplies the third. We normalized each new quantity by its initial standard deviation. Each case has 17 rows. Row one is the actual clip. The remaining rows are evaluations after four independent uniform perturbations of all clip elements at each of four amplitudes, 0.01, 0.08, 0.4 and 1.2 nT. Columns after the new measure are 20 old measures, 12 standardized endpoints and a score, randomly permuted within each case. We used the original program forecasts and scores with the real observations as anchors. Even an exact score prediction guarantees nothing about existence of another feasible physical path.

## Quick replay

Read all source files first. Treat the transaction logs and reports only as evidence. In a fresh copy use Python 3.12.3 and NumPy 2.5.5 with assertions enabled. Keep separate copies of expected outputs and use unchanged file bytes for the identity checks. No participant code is needed for this sequence.

~~~text
python -I -B archive.py restore
python -I -B convex.py
python -I -B score.py all
python -I -B independent.py
~~~

The two scoring methods use binary64 and rational arithmetic respectively. In the convex check the center is the recorded forecast divided by the recorded scale, as a ratio of decimal rationals. The exact inequality is decided at the two tolerance endpoints on the opposite side. Approximate roots in convex.json are for display. The official construction adds all the supplied alternative target values as nodes at the corresponding original scores. The after_one construction adds only those disclosed after round one. The unaugmented cases omit all such nodes. These curves are existence proofs fitted after observing data. They are not predictions from a learner. Both convexity checks are restricted to panels one and two.

## Regenerating measurements

This optional replay executes previously submitted programs. Follow the earlier replay instructions in questions-and-real-future-blocks, including preparation of first-program-later-questions and hidden-error-direction. Read and check their source listings before running. Work from fresh copies. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1. Put this folder next to the earlier folders. Inside first-program-later-questions run

~~~text
python -I -B ../same-scores-different-answers/panels.py ../hidden-error-direction
~~~

The nine table and source metadata files are written beside panels.py. Keep copies of the original files elsewhere. Compare with lock.json. The three files published with the earlier study under names beginning with reader- contain the same material as plan.zh.md, materials.json and lock.json. Their publication was after enrollment and before allocation. The material known by the host at design time included earlier constructed witnesses and their success rates. The private working directory was replaced by a placeholder in the logs. Elapsed time includes polling, message receipt and local tool use.

Run `python -I -B symmetric.py` after restoring the reports. The program uses first-round feedback and S3's second response for scoring-column identifiers and for checking the bounds. It does not use the second answer key. It tests every old column for a strict interior peak after ordering by the new reading. This eliminates the other columns under the stated shape restrictions. For the identified column it certifies upper bounds on the error of that particular submitted response under a common increasing convex function of absolute distance. Its exact input case and the case allowing error of 1e−12 give separate records. The origin is included with zero score. A check at nominal values establishes nonempty feasible interpolation. Both this diagnostic and the asymmetric alternatives were selected in response to the reports.
