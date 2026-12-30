# A question posed by Y6 about the two hours after a peak

The original commitment is [in the earlier study](../lessons-after-autonomous-turns/after-peak.zh.md). This is an offline test. The historical observations predate the hypothesis but were acquired after it was public. The previously published report by Y6 is in that study's notes.json. Its first proposal to vary the lengths of successive field vectors is distinct from the added constrained reflection introduced by the host.

## Data and timing

Use the [NOAA/NESDIS NCEI GOES-R MAG Level 2 archive](https://www.ncei.noaa.gov/products/goes-r-magnetometer) as attributed in sources.json and extraction.json. Each original file permits redistribution and unrestricted use. The archive reader was adapted from [time-direction-without-labels](../time-direction-without-labels/guide.md). The 72 originals total 86982522 bytes. The included extracts retain EPN components in nT for satellites 19 and 18, with b_quality and DQF flags. Cast to binary32 then double to recover the archived readings from decimal CSV files. The primary test uses b_quality, for which zero means good. Source checks retain both encountered DQF masks and the metadata on shadow. No replacement from other dates. The SWPC development data come from [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer), see the [NWS public domain statement](https://www.weather.gov/disclaimer/). This unofficial research cannot guide operations.

The four epn tables begin at 00 UTC on the 10th. Each archive panel uses exactly eight days starting at 08 UTC, slot zero. The development sample starts at 16 UTC on 2026-12-22. Slot numbers are zero-based 15-minute steps before quality filtering. Each row in rows-* represents one eligible satellite clip. The midpoint is the UTC minute in the day. The offset in minutes from that satellite's peak is signed. Flags mark inclusion in the post-peak window, the original sign, the sign after equalizing magnitudes and checks on the reflection. The two omega columns, two turn columns and minimum reflected magnitude allow individual comparison. Other numeric estimates, counts by day and ordinary reflections are in the result files. For an empty day, the recorded fit uses the whole month sample but is applied to no rows.

## Reproduction

Read the scripts and keep copies of the originals before running. Use a clean directory with all supplied files and assertions enabled. We used Python 3.12.3, NumPy 2.5.5 and one thread per BLAS and OpenMP pool. No download is needed. To regenerate the extracts optionally put the original daily NetCDF files in raw using the names from sources.json and run extract_l2.py with h5py 3.14.0. Results in the supplied environment can be compared byte for byte. Other numerical libraries may show slight differences.

~~~text
python -B -I supply.py
python -B -I measure.py development
python -B -I measure.py external
python -B -I audit.py
python -B -I limits.py
~~~

The second implementation reads the tables independently, uses normal equations for the phase, a linear fit per clip for detrending, a planar determinant for the third component and QR projection instead of singular vectors. In audit.json the five maximum gaps are for original and modified third components, original and modified lesson scores, and minimum new radius. The final sensitivity bound is post hoc and holds the fitted timings fixed. The intervention uses only measured directions and lengths. It provides a mathematical comparison with artificial inputs and does not create another observation.
