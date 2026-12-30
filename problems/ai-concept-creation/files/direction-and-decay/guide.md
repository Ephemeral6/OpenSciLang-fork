# New consequences of two unassigned questions

These are follow-ups to [the direction record](../direction-with-missing-bands/guide.md) and [the 30-session study](../teaching-across-unseen-questions/guide.md). Use the two earlier attachment folders as siblings of a fresh copy of these files and keep the expected JSON outputs separately. `recover.py` can also take their common parent directory as its argument. Read the scripts and source listing first. Python 3.12.3 and NumPy 2.5.5 were used with BLAS and OpenMP thread counts set to 1. The raw observation and processing credit is [Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C), T. F. Brooks, D. S. Pope and M. A. Marcolini, UCI, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Rows are grouped, subset, scaled and masked as in the earlier study.

~~~text
python -B recover.py ..
python -B prepare.py
python -B assemble.py
python -B unpack.py
python -B band_change.py fourth
python -B audit_fourth.py
python -B detail.py
python -B check_detail.py
~~~

The earlier source listing is unpacked to confirm the signed versions in the second plan. Neither new calculation needs to run a participant model. `notes.json` in the 30-session study includes L44's question, lesson and final report. Its proposed test and its actual predictive program are different objects. Only an independently implemented diagnostic extrapolator is assessed here. The earlier direction file contains a local time and the raw host digests. The new lock combines three additional questions considered before scoring curves. The latter file is a local record. The source, observations, quoted answers and host expectations should be considered separately.

In directions-fourth, the order within the shift error vectors is a translation toward higher frequencies, no translation, then the reverse translation. UV, VW and UW refer to successive paired log-speed slopes after row centering. The primary comparison was UW. In detail, initial and later windows use rows 1–3 and 2–4 respectively. The keys in early and late are reference row numbers counted from 1. The main shrinkage rate is estimated on the earlier triples using reference row 2. No coefficient is selected on the new values. The additional norm decomposition in detail-check is a post-outcome explanation. The filename convention uses a hyphen for the saved verification and an underscore for the verifying program.
