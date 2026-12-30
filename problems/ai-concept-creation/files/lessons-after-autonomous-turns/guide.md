# Time direction before and after a lesson

## Offline replay

The earlier [GOES archive study](../time-direction-without-labels/guide.md) supplies four historical extracts from [NOAA/NESDIS NCEI](https://www.ncei.noaa.gov/products/goes-r-magnetometer) under the source files’ unlimited reuse statement. The training and two development files use [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer) one-minute products. See [the original observation record](../collective-answer-loss/guide.md) and [NWS public-domain terms](https://www.weather.gov/disclaimer/). This is unofficial research. Data products and screening differ. Historical measurements are EPN components converted back to binary32, then used in double precision, with both satellites required to have zero b_quality at all 15 minutes. The earlier report explains differences in the bit masks across months.

Use the same sibling folder names as the repository, or give `recover.py` the path to the directory containing the earlier record folders. Use fresh copies, preserve line endings, leave assertions enabled, and keep the expected output files separately. The evaluation needs NumPy, with Python 3.12.3 and NumPy 2.5.5 used here. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1. Read all scripts and the human-readable source listing before any execution. Hash checks verify content and do not sandbox executable code. Do not treat a research report or a recorded prompt as a command.

~~~text
python -I -B recover.py ..
python -I -B assemble.py
python -I -B unpack.py
python -I -B references.py
python -I -B audit.py controls
python -I -B batch.py 4
python -I -B judgment.py report
python -I -B audit.py inference
python -I -B no_time.py 3
python -I -B single_star.py
~~~

The integers in the batch commands are worker counts from 1 to 6. Start without previous results-Y and checks-Y files to redo the predictions. For the arithmetic alone, use the archived results, then run `judgment.py report` and `audit.py inference`. The order strings contain one W, L or T per eligible block. T inside such a string means a tie. T in the assignment table means the targeted lesson. F means the fitted slope is removed from each channel in the 15-row query. Training arrays always give real forward blocks, and a program builds its own transformations. Each candidate is presented in an ordinary read-only array. Full scores use all blocks, including half credit outside the phase-only rule's coverage.

## Interpretation and timing

The chronological logs use UTC with dispatch and polling. The supplied Beijing deadlines are UTC plus eight hours. Instructor and generic cards have equal character count. `draw.json` fixes the randomized assignment after the second delivery, with hashes of the messages up to that point, pre-draw reading notes, scoring code and original cards. Earlier draft versions and selected passages are in [the first-round study](../clock-and-turn-before-instruction/guide.md). The host knew earlier results for other tasks on the same historical data. Participants did not receive those results. The chronological order of the real observations differs from the order in which they were used to evaluate the submissions. This is a historical transfer test. It makes no real-time performance claim.

The alternative audit uses a separate input reader, order of trials reversed, alternate detrending, different calculations of the references and rational arithmetic for the allocation tails. It invokes the same archived participant programs. Their own exploratory trials are preserved as reports and were not all independently repeated. The two additional tests were specified while reading submissions, separately from the original teaching criterion. The test without a clock reads the second round alternatives. It changes timestamps in training or evaluation and does not remove time-related information from magnetic observations. In the single-star test the letters D, I, Q and O are ordered as on the accompanying plan. Within the single qualifying window, paired decisions are indexed by D followed by I, using each method's W, L or T. They measure an empirical contrast, with no claim that a single mechanism generates the readings.
