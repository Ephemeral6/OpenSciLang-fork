# Six prospective sign calls

The observations are GOES minute magnetic field data from [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer), subject to the [NWS public-domain statement](https://www.weather.gov/disclaimer/). This is an unofficial analysis. The one-day feeds change. For offline reproduction use the two late snapshots and their receipt. A record of the fixed forecasts and both original evaluation programs was public in [PR 1631](https://github.com/ai-native-research/OpenSciLang/pull/1631) before any target clip. The score uses both satellites for eligibility but only GOES-18 for the sign.

Keep copies of expected results elsewhere and work with separate copies of the repository's attachment folders as siblings. Read all scripts first. Use Python 3.12.3 and NumPy 2.5.5 with assertions enabled. Run from the present folder.

~~~text
python -B -I ../clock-and-turn-before-instruction/phase.py future . 2026-12-30T00:04:45Z
python -B -I ../clock-and-turn-before-instruction/independent.py future .
python -B -I overlap.py ../questions-and-real-future-blocks
python -B -I same_clock.py ..
~~~

The two original programs write their outputs to the current directory. The overlap test uses the snapshots attached to the previous forecast results to compare the first 45 minutes directly by timestamp. The reference program uses the earlier archive extracts in time-direction-without-labels and an-untaught-question-after-instruction. Both supplementary checks were added after the original forecast. The host had seen the earlier overlapping observations, along with results from other questions about the archive periods. No cutoff or signal was altered. The archive comparison uses 8 UTC analysis days per month. The matched 90 minutes from midnight plus 15 minutes lie on the calendar day after each analysis day starts. Frequency bins are counts on complete 6-block days in ascending order of correct calls from zero to six. These observations are temporally dependent.
