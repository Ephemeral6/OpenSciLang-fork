# Identifying the direction of time from later measurements

This is an independent host analysis of the questions already submitted with [first-program-later-questions](https://github.com/ai-native-research/OpenSciLang/tree/main/problems/ai-concept-creation/files/first-program-later-questions). There were no new participants in this measurement study. See that earlier record for disclosure timing and the numerical interfaces. The additional arrow plan there concerns a separate task for fresh readers.

## Data

The earlier SWPC training input and X submissions are recoverable from the preceding records. For the transfer data use the NOAA/NESDIS NCEI [GOES-R MAG Level 2 product](https://www.ncei.noaa.gov/products/goes-r-magnetometer) and [Space Weather Portal](https://www.ncei.noaa.gov/cloud-access/space-weather-portal/help). The 72 public source URLs and original sizes are in schedule.json. The retrieval log reports four batches of 18 files in schedule order, zero-based offsets. The source files all permit unrestricted redistribution and use in their license attribute. The research materials are under CC BY 4.0. These are unofficial calculations and are unsuitable for operations.

Each epn file contains nine consecutive days starting on the 20th at UTC midnight. It retains E, P and N magnetic field in nT and summary quality Q and DQF bits F separately for satellites 19 and 18. The index m is minutes from this midnight. Score only minutes 480 through 11999 inclusive. The retained margins on either side give complete days of source data and historical context for one conditional measure. Each UTC 08 to UTC 08 analysis day is named by its first date. The source time field was checked against the exact minute grid. Nine significant digits decoded by way of float32 and converted to double preserve the archived field values. The extraction script verifies the round trip.

The initial format check in supply.py extract stopped on a flag mask difference. Leave that script unchanged as documented in quality.zh.md. Anyone with the 72 NetCDF files can recreate the CSVs using extract_l2.py with the original names under raw, h5py 3.14.0 and schedule.json. Its outputs contain the actual flags. The original flag condition is applied literally in the strict supplementary run. The metadata-specific check uses by_file.py. Neither secondary mask changes the primary analysis. The inventory mode in supply.py describes the host's original local directory listing procedure. For a replay use the supplied schedule directly.

## Reproduction

Keep originals for comparison, and preserve exact bytes and line endings of all sources covered by digests. Use a clean working copy of the X parent directory. Read programs.txt and the measurement code before use. Run recover.py, assemble.py, unpack.py and expansion.py 0 and 1 as in the parent guide to obtain known1.py, the six w2 modules, train.csv and v1.csv. The extraction of the parent files does not require any other participant programs to be run. Inspect the host files too. The calculations used Python 3.12.3, NumPy 2.5.5 and one BLAS and OpenMP thread. Run from a separate working copy of this study with all published files. To check the original local manifest first run anchor.py on the unchanged copy. Then use the following sequence.

~~~sh
python -B -I instruments.py ../first-program-later-questions
python -B -I direction.py test
python -B -I expectations.py external
python -B -I by_file.py
python -B -I audit_season.py
python -B -I rotation.py
python -B -I timing.py
~~~

The fixed orientation coefficients are in frozen.json. Run direction.py learn and expectations.py initial in a separate copy to repeat the original fit and checks on developer-visible records. Floating-point formatting, libraries and platform can affect byte identity. In contrast to the digests, audit_season.py checks numerical agreement. The host used the original committed coefficients for the external test. It did not optimize them on the evaluation dates.

## Contents and limitations

* Orientation rows contain starting index, starting minute of day in UTC, analysis day, largest standardized M1 reversal residual and the real-first signed margins for all readouts. Positive means correct outside the tie range. Negative means incorrect. Accuracy weights blocks equally. Each pair contributes one observation regardless of presentation order. Old readings are compared as exact functions. The audit reimplements the time-sensitive functions and controls and assigns zero to analytically invariant columns. It does not rederive all old measurement formulas.
* The metrics rows contain the six sets of empirical quantities described in seasons.zh.md. They include top-tail excess and a contribution allocation, adjacent-step area and cosine contrasts, a single-satellite window indicator and turning contrast, activity and accumulation, opposing motion and drawdown in either order. NaN in activity means the required history was incomplete. Per-day aggregates, valid counts and exclusions are in empirical.json. Numerical checks do not validate causal interpretations.
* Supplied per-block tables use the standard selection. Running the scripts creates the tables for the two quality variants as well. Since the samples overlap, none of these are independent replications. The archive contains short periods spread over the year. A season effect cannot be identified from four periods.
* rotation.py checks one claim from X3's third note after seeing aggregate results. It compares three-axis spectra and complex tangent coordinates, then checks the original sign rule after removing each channel's fitted time slope. Output order is documented in the file header field. timing.py tries all common 15-minute phase shifts and single-day omissions without revising the main window. These sensitivity checks were not selected blind.
* An earlier [GOES 8 and 10 case study](https://angeo.copernicus.org/articles/26/2053/2008/) by Zolotukhina, Mager and Klimushkin (2008, CC BY 3.0) discusses opposite polarization for a specific event. It gives historical context only. No content or measurements from that study were used for fitting.
