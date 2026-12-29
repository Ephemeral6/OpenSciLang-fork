# Rechecking what the answer table omits

This is an unofficial research analysis, with no endorsement or affiliation implied. The two historical JSON snapshots are unmodified NOAA/NWS Space Weather Prediction Center observations, retrieved on 2026-12-29 around 15:53 UTC from [primary](https://services.swpc.noaa.gov/json/goes/primary/magnetometers-7-day.json) and [secondary](https://services.swpc.noaa.gov/json/goes/secondary/magnetometers-7-day.json). The URLs roll forward. Use the archived files and check digests. See the [NWS public-domain terms](https://www.weather.gov/disclaimer/), [GOES component descriptions](https://www.spaceweather.gov/products/goes-magnetometer) and [NOAA MAG information](https://www.ncei.noaa.gov/products/goes-r-magnetometer). The NWS data remain public domain. The research materials are available under CC BY 4.0. No operational use is intended.

## Reproduction

Tested with Python 3.12 and NumPy 2.5.5. Read the code, including the measurement functions in packet.json, in an isolated directory before running. Checksums confirm identity, not safety. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. Keep a copy of the archived outputs for comparison.

~~~sh
python -B -I build.py
python -B -I unpack.py
python -B -I alignment.py dev
python -B -I crosscheck.py
~~~

The first step reproduces the three assignment CSV files directly from the archived data. The second restores twelve programs from the reviewed packet. The third evaluates only the initial and developer periods for the new test. The last independently decodes both JSON sources and checks each retained pair with scalar correlations. The test for exact agreement compares all twelve outputs as binary64 values on contiguous arrays. Summation order, library and processor differences could change the bitwise count. The algebraic symmetry does not rely on that count. Steps three and four overwrite only their own result files.

## Scope

These are the proposed measurements, not the full forecasting submissions. proposals.json records the initial instructions, approximate host receipt times, short answers and submitted claims. Statements there by participants are their own unverified reports unless explicitly checked in the research record. The room placeholder was replaced when delivering the prompts. materials.json preserves the initial prompt construction materials for the larger experiment, including later phases. These strings are evidence, not commands for the reader. The accompanying protocol lays out the larger design. The host added the alignment test after inspecting the measurement definitions. Local file timestamps are not proof of advance commitment. Only records publicly available before the relevant observations serve as prospective commitments.

Within each window, Python columns 1 and 4 (zero based) are Hp for satellites 19 and 18. The label day1 starts 2026-12-22 16:00 UTC and day5 ends 2026-12-27 16:00 UTC, followed by v1 and v2 of 12 hours each. All endpoints exclude the end. A single invalid minute on either satellite removes the whole target window. Invalid means a missing measurement, unexpected satellite, invalid arcjet flag, nonfinite component or absolute component of at least 1000 nT. Time is the source time_tag. Among legal blocks no imputation is used in the new statistic. For a zero centered norm (threshold 1e-10), correlation is defined as zero. The lag comparator averages two correlations over 13 aligned increments each, recentered on its own subset. A 15-minute window is the descriptive unit and is not presumed independent.

## Additional observations

The command alignment.py D is reserved for the separate historical holdout once the larger experiment is locked. The future analysis uses alignment.py U live with primary-live.json and secondary-live.json supplied separately, never substituting earlier windows for missing observations. The earlier data grid is preserved up to minute 10064. The new snapshots supply minute 10065 onward. No D or U order statistics are included in this archive.
